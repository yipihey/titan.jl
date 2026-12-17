"""Run with python3 -B test/test_cloud_work.py."""
from fractions import Fraction
from pathlib import Path
import sys
import unittest
from types import SimpleNamespace

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_enthalpy import measure
from cloud_heat import L_SUN
from cloud_boundary_work import audit, compare_budget, records, stage_precision
from cloud_line_budget import budgets, line_energy, summary
from trace_work import GAMMA, solve_work


class Flux(unittest.TestCase):
    def test_line_refresh_sign_cancellation_and_zero_escape(self):
        rows=[dict(time_s=i,time_lo_s=0.,escaped_erg=x,imbalance_erg=y,held_minus_escaped_erg=z)
              for i,(x,y,z) in enumerate(((8.,2.,-3.),(-2.,-2.,1.)),1)]
        r=summary(rows)
        self.assertEqual((r["imbalance_erg"],r["refresh_erg"],r["remainder_erg"]),(0.,2.,-2.))
        self.assertEqual(r["abs_escape_erg"],10.)
        self.assertEqual(r["abs_imbalance_per_escape"],.4)
        self.assertEqual(r["abs_refresh_per_escape"],.4)
        self.assertEqual(r["abs_remainder_per_escape"],.2)
        self.assertIsNone(summary([dict(rows[0],escaped_erg=0.)])["abs_remainder_per_escape"])

    def test_wide_cloud_stage_totals_and_clock(self):
        base = Path(__file__).resolve().parents[1]/"docs/verification/z19-wide/first"
        totals = list(budgets([base]))
        self.assertEqual(len(totals),23)
        core = list(records(base/"core.csv"))
        self.assertEqual(len(core),24)
        self.assertEqual(float(core[0]["core_du_erg"]),0.)
        for saved,row,shell in zip(records(base/"lines.csv"),totals,core[1:],strict=True):
            self.assertEqual({k:str(v) for k,v in row.items()},saved)
            for key in ("step","time_s","time_lo_s"):
                self.assertEqual(saved[key],shell[key])

    def test_refinement_covers_exact_archived_interval(self):
        root = Path(__file__).resolve().parents[1]/"docs/verification/continuum/angular/continued"
        solver = {int(r["step"]):r for r in records(root/"solver.csv")}
        lines = next(r for r in records(root/"lines.csv") if r["step"] == "73")
        totals = list(records(root/"refine/resolution.csv"))
        parts = list(records(root/"refine/substeps.csv"))
        self.assertEqual([int(r["bins"]) for r in totals], [1,2,4])
        self.assertEqual(len(parts), 7)

        def clock(row, name="time"):
            # Preserve both binary64 components, including the alternating
            # low part at odd quarter steps.
            return Fraction(float(row[name+"_s"])) + Fraction(float(row[name+"_lo_s"]))

        start = clock(solver[72])
        duration = Fraction(float(solver[73]["dt_s"]))
        self.assertEqual(start + duration, clock(solver[73]))
        for total in totals:
            n = int(total["bins"])
            self.assertEqual(int(total["accepted"]), n)
            self.assertEqual(clock(total), clock(solver[73]))
            rows = [r for r in parts if int(r["bins"]) == n]
            self.assertEqual(len(rows), n)
            escaped = imbalance = 0.
            for i,row in enumerate(rows,1):
                self.assertEqual((row["step"],int(row["bin"]),row["mode"]), ("73",i,"trbdf2"))
                self.assertEqual(clock(row,"from"), start + (i-1)*duration/n)
                self.assertEqual(Fraction(float(row["dt_used"])), duration/n)
                self.assertEqual(clock(row,"target"), start + i*duration/n)
                self.assertEqual(clock(row), clock(row,"target"))
                escaped += float(row["escaped_erg"])
                imbalance += float(row["imbalance"])
            self.assertEqual(escaped, float(total["escaped_erg"]))
            self.assertEqual(imbalance, float(total["imbalance_erg"]))
            for key in ("T","rho"):
                self.assertEqual(total[key], rows[-1][key])
        for key in ("escaped_erg","imbalance_erg"):
            self.assertEqual(float(totals[0][key]), float(lines[key]))

    def test_pressure_on_absolute_branch_steps(self):
        p = Path(__file__).resolve().parents[1]/"docs/verification/continuum/angular/continued"
        old = {int(r["step"]):r for r in records(p/"conservation.csv")}
        a = list(audit(p,[p/"retry"],ledger=True))
        self.assertEqual([r["step"] for r in a],[33,34,74])
        corrected = records(p/"retry/conservation.csv")
        published = records(p/"retry/check.csv")
        for row,new,expected in zip(a,corrected,published,strict=True):
            check = compare_budget(old[row["step"]],new,row)
            self.assertEqual({k:str(v) for k,v in check.items()},expected)

    def test_archived_line_powers_across_restart(self):
        base = Path(__file__).resolve().parents[1]/"docs/verification/continuum/angular"
        run = [base/"transient",base/"continued"]
        rows = list(budgets(run))
        self.assertEqual(len(rows),78)
        self.assertEqual(rows[26]["escaped_erg"],5.091182493829212e43)
        extended = list(budgets([*run,run[-1]/"late"]))
        self.assertEqual(len(extended),84)
        self.assertEqual(rows,extended[:78])
        self.assertEqual(extended[-1]["escaped_erg"],2.794841486655939e44)
        after = list(budgets([*run,run[-1]/"late",run[-1]/"resumed"]))
        self.assertEqual(after[:84],extended)
        self.assertEqual(len(after),90)
        for row,saved in zip(after[84:],records(run[-1]/"resumed/lines.csv"),strict=True):
            self.assertEqual({k:str(v) for k,v in row.items()},saved)
        with self.assertRaisesRegex(ValueError,"step"):
            list(budgets(run[::-1]))

    def test_neutral_channel_crossing_and_domain_integral(self):
        root = Path(__file__).resolve().parents[1]/"docs/verification/continuum/angular/continued/resumed"
        core = list(records(root/"central.csv"))
        self.assertEqual([int(r["step"]) for r in core],list(range(1,91)))
        self.assertEqual([int(r["step"]) for r in core if float(r["neutral"])>float(r["hm"])],
                         list(range(79,91)))
        for local,total in zip(core[27:],records(root/"integrated.csv"),strict=True):
            self.assertEqual((local["step"],local["time_s"]),(total["step"],total["time_s"]))
        self.assertAlmostEqual(float(core[-1]["neutral"])/float(core[-1]["net"]),.6832,places=4)
        self.assertAlmostEqual(float(total["neutral_s"])/float(total["net_s"]),.1865,places=4)

    def test_signed_stage_power(self):
        end = {"stage":"endpoint","power":-2.}
        for mode in ("be","be_fallback"):
            self.assertEqual(line_energy(mode,3.,[end],"power"),-6.)
        with self.assertRaisesRegex(ValueError,"order"):
            line_energy("trbdf2",3.,[end,end],"power")

    def test_pressure_spacing_precedes_flux_cancellation(self):
        big = 2.**60
        data = [dict(point="endpoint",weight=1.,dt_s=2.,Au=-1.,E=3*big,stage_erg_s=-big),
                dict(point="endpoint",weight=1.,dt_s=2.,Au=-1.,E=3.,stage_erg_s=-2.)]
        self.assertEqual(stage_precision(data),dict(stage_change_erg=0.,pressure_spacing_erg=512.))
        data[1]["Au"] = 1.
        with self.assertRaisesRegex(ValueError,"geometry"):
            stage_precision(data)

    def test_pressure_work_only(self):
        old = dict(step=1,dE_tot=-9.,flux_work=10.,src_net=1.,imbalance=0.,
                   h2_held_erg=1.,h2_escaped_erg=1.)
        new = dict(old,flux_work=8.,imbalance=-2.)
        prediction = dict(step=1,delta_all_erg=-2.,stage_change_erg=-2.)
        self.assertEqual(compare_budget(old,new,prediction)["gap_in_flux_ulps"],0.)
        for key in ("step","dE_tot","src_net","h2_held_erg","h2_escaped_erg","imbalance"):
            with self.assertRaises(ValueError):
                compare_budget(old,{**new,key:3.},prediction)

    def setUp(self):
        # Negligible outer-boundary flux, outward power 4 at the shared face.
        self.snap = SimpleNamespace(time=1.,
            state=dict(r=[0.,1.,2.], w=[0.,2.,0.], rho=[1.,1.], T=[1.,2.],
                       E_1=[1.,2.], E_2=[2.,3.]),
            mass=[2.,4.], config={"radiation":{"ngroups":2},"convection":{"enabled":True}},
            frame=dict(L_conv=[2/L_SUN,2/L_SUN], cv_heat=[-2.,1.]))

    def test_signed_transport(self):
        a = measure(self.snap,1)
        self.assertAlmostEqual(a["power_erg_s"],4)
        self.assertEqual(a["radiation"],4.)
        for v in self.snap.frame.values():
            v[:] = [-x for x in v]
        self.assertAlmostEqual(measure(self.snap,1)["contrast"],-a["contrast"])

    def test_cancellation(self):
        self.snap.state["w"][1] = 0.
        self.snap.frame["cv_heat"] = [2.,-1.]
        self.assertIsNone(measure(self.snap,1)["contrast"])
        self.snap.frame["cv_heat"] = [-2.,1.]
        with self.assertRaisesRegex(ValueError,"at rest"):
            measure(self.snap,1)
        self.snap.frame["cv_heat"][0] = 2.
        with self.assertRaisesRegex(ValueError,"neighbouring"):
            measure(self.snap,1)


class Work(unittest.TestCase):
    def setUp(self):
        self.start = dict(step=5,solve=1,dt=GAMMA,θ=.5)
        self.rows = dict(
            iteration=[dict(it=i,residual=i,gmres=g,did_cauchy="true")
                       for i,g in ((1,4),(2,7))],
            residual=[dict(it=i,residual=i,idx=3,raw=1.,weight=1.,scale=1.,
                           eq="energy",block=2,trueres=1.) for i in (1,2)],
            linear=[dict(residual=k,iters=g,relres=.01,rtol=.01,met="true",product=i)
                    for i,(k,g) in enumerate(((1,4),(2,3),(2,4)),1)])

    def test_repeat_and_extra_work_overlap(self):
        result = solve_work(self.start,self.rows,1.)
        self.assertEqual((result["gmres"],result["extra_gmres"],result["repeat_gmres"]),(11,4,7))
        self.assertEqual(result["at_accepted_dt"],1)
        self.rows["residual"][1]["raw"] = 1.0000000000000002
        changed = solve_work(self.start,self.rows,.5)
        self.assertEqual((changed["repeat_gmres"],changed["at_accepted_dt"]),(0,0))

    def test_missing_iteration_cost(self):
        self.rows["linear"].pop()
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            solve_work(self.start,self.rows,1.)


if __name__ == "__main__":
    unittest.main()
