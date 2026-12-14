"""Validate the projected solver window with the archived search and costs."""
from pathlib import Path
import sys
import unittest

repo = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(repo/"scripts"))
from compare_projection_window import searches, records, summary, material, restricted, key
from compare_cloud_window import trial_targets
from cloud_energy_compare import observations


class ProjectionTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        p = repo/"docs/verification/z19-gravity-time/recovery/projection"
        cls.trials = list(records(p/"search.csv"))
        cls.attempts = list(records(p/"attempts.csv"))
        cls.summary = list(records(p/"summary.csv"))[-1]
        cls.steps = [dict(r,absolute_erg=rad["absolute_erg"],wall_s=cost["wall_s"])
                     for r,rad,cost in zip(*(records(p/f"{k}.csv") for k in ("sequence","radiation","cost")),
                                           strict=True) if r["goal"]=="2"]

    def test_searches(self):
        decisions = list(searches(self.trials,173,183))
        self.assertEqual(len(decisions),60)
        self.assertEqual(sum(r["passed"] for r in decisions),10)
        self.assertEqual(self.attempts,[{k:str(v) for k,v in r.items()} for r in decisions])

    def test_missing(self):
        with self.assertRaisesRegex(ValueError,"Incomplete line search"):
            list(searches(self.trials[:5],173,183))

    def test_restrictions(self):
        skipped = [dict(step=r["step"],solve=r["solve"],iteration=r["iteration"],
                        rounds="0",selected="0") for r in self.attempts if r["passed"]=="False"]
        def check(rows,retries=()):
            return list(restricted(self.trials,rows,retries,173,183))
        self.assertEqual(check(skipped),[])
        first = skipped[0]
        retry = [r for r in self.trials if key(r)==key(first)]
        selected = [first|dict(rounds="1",selected="2"),*skipped[1:]]
        refit, = check(selected,retry)
        self.assertEqual((refit["selected"],refit["trials"]),(2,12))
        for rows,trials in [(skipped[1:],()),(selected,()),(skipped,retry),
                            ([first|dict(rounds="1"),*skipped[1:]],()),
                            (selected,retry[:-1]),(selected,[r|dict(k="1") for r in retry])]:
            with self.assertRaises(ValueError):
                check(rows,trials)

    def test_damping(self):
        for k,v in [("merit","inf"),("alpha","0"),("passed","false"),("step","173")]:
            with self.subTest(key=k),self.assertRaises(ValueError):
                list(searches([self.trials[0]|{k:v}],173,183))

    def test_totals(self):
        row = summary("projected",self.steps)
        self.assertEqual({k:str(v) for k,v in row.items()},self.summary)
        self.assertEqual(row["steps"],10)
        self.assertEqual(row["be"],0)
        self.assertEqual(row["gmres"],11447)

    def test_invalid_budget(self):
        for k in ("dE_tot","absolute_erg","held_erg","wall_s","imbalance"):
            with self.subTest(key=k),self.assertRaises(ValueError):
                summary("invalid",[self.steps[0]|{k:"nan"}])

    def test_material(self):
        step = dict(step=2,goal=2,mode="be",dt_s=2,rejected_newton=0,rejected_error=0)
        first = dict(step=2,solve=3,theta=1,dt=2,relative=0,thermal=0,ratio=2e-5,
                     limit=1e-6,repeat_solve="true",gas_erg=-4.)
        final = first | dict(solve=4,ratio=1e-6,repeat_solve="false",gas_erg=-1.)
        def check(*rows):
            return list(material([step],rows,1e-6))
        self.assertEqual(check(first,final),[dict(step=2,repeats=1,discarded_stages=0,
                                                gas_erg=-1.,peak_ratio=1e-6)])
        for rows in ([first], [first|dict(repeat_solve="false")], [first,final|dict(dt=4)],
                     [first,final|dict(solve=3)], [final|dict(thermal=1e-4)]):
            with self.assertRaises(ValueError):
                check(*rows)

    def test_repeated_material_failures(self):
        p = repo/"docs/verification/z19-gravity-time/recovery/projection/repeats"
        attempts = list(searches(records(p/"search.csv"),176,177))
        self.assertEqual([{k:str(v) for k,v in row.items()} for row in attempts],
                         list(records(p/"attempts.csv")))
        rejected = {a["solve"] for a in attempts if not a["passed"]}
        data = list(records(p/"material.csv"))
        self.assertEqual(len(data),50)
        step = list(records(p/"sequence.csv"))[-1]
        checked, = material([step],data+list(records(p/"accepted.csv")),1e-6)
        self.assertEqual(checked["repeats"],48)
        self.assertEqual(checked["discarded_stages"],2)
        self.assertLessEqual(checked["peak_ratio"],1e-6)
        for i in (0,25):
            midpoint = data[i]
            self.assertEqual((float(midpoint["theta"]),midpoint["repeat_solve"]),(.5,"false"))
            endpoints = data[i+1:i+25]
            self.assertEqual([int(r["iteration"]) for r in endpoints],list(range(2,26)))
            self.assertEqual(len({r["gas_erg"] for r in endpoints}),1)
            for r in endpoints:
                self.assertIn(int(r["solve"]),rejected)
                self.assertEqual(r["repeat_solve"],"true")
                self.assertLessEqual(max(float(r["thermal"]),float(r["relative"])),float(r["limit"]))
                self.assertGreater(float(r["ratio"]),float(r["limit"]))

    def test_reject_stage(self):
        # Two attempts can finish their line transfer at the same dt.
        # The controller can rebuild the endpoint Jacobian without a
        # timestep halving. Only the accepted residual belongs in the sum.
        from compare_projection_window import GAMMA, C2
        step = dict(step=2,goal=2,mode="trbdf2",dt_s=2,rejected_newton=0,rejected_error=0)
        midpoint = dict(step=2,solve=3,theta=.5,dt=2*GAMMA,relative=0,thermal=0,
                        ratio=1e-10,limit=1e-6,reject_stage="false",gas_erg=0.)
        rejected = midpoint|dict(solve=5,theta=1.,dt=2*C2,ratio=2e-5,
                                 reject_stage="true",gas_erg=100.)
        final = rejected|dict(solve=7,ratio=1e-6,reject_stage="false",gas_erg=-1.)
        def check(*rows):
            return list(material([step],rows,1e-6,reject=True))
        self.assertEqual(check(midpoint,rejected,final),
                         [dict(step=2,rejected_stages=1,discarded_stages=0,
                               gas_erg=-1.,peak_ratio=1e-6)])
        for bad in (dict(reject_stage="false"),dict(ratio=0.),dict(dt=-1),
                    dict(theta=0),dict(solve=3)):
            with self.subTest(edit=bad),self.assertRaises(ValueError):
                check(midpoint,rejected|bad,final)
        with self.assertRaises(ValueError):
            check(midpoint,rejected)

    def test_complete_gas_history(self):
        p = repo/"docs/verification/z19-gravity-time/recovery/projection/repeats/window"
        data = list(material(records(p/"sequence.csv"),records(p/"material.csv"),1e-6))
        self.assertEqual([{k:str(v) for k,v in r.items()} for r in data],
                         list(records(p/"checked.csv")))
        self.assertEqual(sum(r["repeats"] for r in data),96)

    def test_decrease_searches(self):
        p = repo/"docs/verification/z19-gravity-time/recovery/projection/decreases"
        checks = list(restricted(records(p/"search.csv"),records(p/"restrictions.csv"),
                                 records(p/"decreases.csv"),173,178))
        self.assertEqual([r["selected"] for r in checks],[25,12,17])
        before,after = observations(p,"decreases")
        for row in checks:
            self.assertTrue(row["passed"])
            row.update(gas_before=before[key(row)],gas_after=after[key(row)])
        self.assertEqual([{k:str(v) for k,v in r.items()} for r in checks],
                         list(records(p/"refits.csv")))

    def test_trial_targets(self):
        p = repo/"docs/verification/z19-gravity-time/recovery/projection/decreases"
        rows = list(records(p/"sequence.csv"))
        def stamp(r):
            return float(r["time_s"]),float(r["time_lo_s"])
        first,last = stamp(rows[0]),stamp(rows[-1])
        reference = [(first,173),(last,193)]
        for parts in (1,2,4):
            schedule = trial_targets(reference,rows,parts)
            self.assertEqual(len(schedule),1+5*parts)
            self.assertEqual([x[0] for x in schedule[::parts]],list(map(stamp,rows)))
            self.assertEqual([x for x in schedule if x[1]],reference)
        for changed in (rows[1:],rows[:-1],rows[:2]+rows[3:],
                        rows[:-1]+[rows[-1]|dict(time_lo_s=0)]):
            with self.assertRaises(ValueError):
                trial_targets(reference,changed,2)


if __name__=="__main__":
    unittest.main()
