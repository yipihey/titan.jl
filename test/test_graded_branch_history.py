"""Compare freely evolving branches by accepted step and compensated time."""
import csv
from math import fsum, isfinite
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_branch_report import measure,verify_energy
from graded_branch_energy import TERMS,compare

DATA = Path(__file__).resolve().parents[1]/"docs/verification/graded-transfer/options/cloud209/branch"


def read(file):
    with (DATA/(file+".csv")).open() as stream:
        return list(csv.DictReader(stream))


class BranchHistory(unittest.TestCase):
    def test_accepted_stage_storage(self):
        def table(name):
            return [{k:float(v) for k,v in r.items()} for r in read("resumed/"+name)]
        paired = table("paired")
        for p,t,r in zip(table("parent_roots"),table("trial_roots"),paired,strict=True):
            for result in (p,t):
                self.assertEqual((result["step"],result["k"]),(r["step"],r["k"]))
                # At fixed mass the nearest possible binary64 energy is
                # an integer number of spacings from the archived value.
                units = result["gas"]/result["spacing"]
                self.assertAlmostEqual(result["old_best"]/result["spacing"],
                                       units-round(units),places=13)
                jump = (result["new_best"]-result["rebased"])/result["shift_spacing"]
                self.assertAlmostEqual(jump,round(jump),places=10)
                self.assertLess(abs(result["new_best"]),abs(result["old_best"]))
            self.assertAlmostEqual((t["gas"]-p["gas"]-r["mid"]-r["endpoint"])/r["spacing"],
                                   0,places=13)
        self.assertEqual([(r["step"],r["k"]) for r in paired],
                         [(i,k) for i in (698,699) for k in range(200,210)])
        for r in paired:
            self.assertEqual(r["net"],fsum(r[k] for k in ("mid","endpoint","radiation")))
            self.assertGreater(r["spacing"],0)
            # Observed outer-shell envelope, in specific energy spacings.
            self.assertLess(abs(r["net"]-r["thermal"])/r["spacing"],3.25e-8)
            units = r["net"]/r["spacing"]
            self.assertLess(abs(units-round(units)),3.25e-8)
        for label in ("parent","trial"):
            ledger = {r["step"]:r for r in table(label+"_conservation")}
            for t,s in zip(table(label+"_terms"),table(label+"_summary"),strict=True):
                self.assertEqual(t["step"],s["step"])
                self.assertEqual(t["imbalance"],ledger[t["step"]]["imbalance"])
                self.assertAlmostEqual((t["gas"]+t["rad"])/s["net"],1,places=12)
        for p,t in zip(table("parent_summary"),table("trial_summary"),strict=True):
            net = fsum(r["net"] for r in paired if r["step"]==p["step"])
            self.assertAlmostEqual((t["outer_net"]-p["outer_net"])/net,1,places=12)

    def test_storage_partition(self):
        parent,trial = (read(f"resumed/{label}_conservation") for label in ("parent","trial"))
        rows = [{k:float(v) for k,v in r.items()} for r in read("resumed/storage")]
        for a,b,r in zip(parent,trial,rows,strict=True):
            self.assertEqual(int(a["step"]),int(b["step"]))
            self.assertEqual(r["step"],int(a["step"]))
            def delta(k):
                return float(b[k])-float(a[k])
            self.assertEqual(delta("imbalance"),r["imbalance"])
            self.assertEqual(delta("flux_work"),r["work"])
            self.assertEqual(delta("src_net"),r["sources"])
            self.assertEqual(delta("h2_escaped_erg")-delta("h2_held_erg"),r["line_gap"])
            self.assertEqual((r["min_gain"],r["max_gain"]),(128.,128.))
            self.assertLessEqual(abs(r["outer"]),r["outer_gross"])
            self.assertLessEqual(r["outer_gross"],r["gross"])
            # Observed envelope after exporting individual shell increments as Float64.
            self.assertLess(max(abs(r[k]) for k in ("parent_error","trial_error")),2e25)
            change = fsum(r[k] for k in TERMS)-r["trial_error"]+r["parent_error"]
            self.assertAlmostEqual(change/1e35,delta("dE_tot")/1e35,places=12)
            absolute = abs(float(b["imbalance"]))-abs(float(a["imbalance"]))
            self.assertAlmostEqual(absolute/1e35,r["weight"]*r["imbalance"]/1e35,places=14)
        def contribution(k):
            return fsum(r["weight"]*r[k] for r in rows[1:])
        self.assertAlmostEqual(contribution("outer")/contribution("imbalance"),0.7565,places=4)

    def test_equal_storage(self):
        shell = dict.fromkeys((*TERMS,"shifted","offset","T"),0.)
        shell.update(spacing=1.,shift_spacing=1.)
        ledger = dict.fromkeys(("imbalance","flux_work","src_net","h2_escaped_erg","h2_held_erg"),0.)
        same = [([shell],dict(ledger,step=1),0.)]
        row, = compare(same,same)
        self.assertEqual((row["weight"],row["gross"],row["imbalance"]),(0.,0.,0.))

    def test_resumed_interval(self):
        rows = read("resumed/history")
        self.assertEqual([int(r["step"]) for r in rows],list(range(694,718)))
        reference = read("history")[-1]
        for r in rows:
            delta = fsum([float(r["trial_s"]),float(r["trial_lo_s"]),
                         -float(r["time_s"]),-float(r["time_lo_s"])])
            self.assertEqual(float(r["delta_s"]),delta)
        summary = read("resumed/performance")
        self.assertEqual([(r["run"],int(r["first"])) for r in summary],
                         [(run,start) for run in ("parent","trial") for start in (694,695)])
        for label,time,lo,log in (("parent","time_s","time_lo_s","parent/allocations"),
                                  ("trial","trial_s","trial_lo_s","resumed/trial_allocations")):
            steps = [s for s in read(log) if int(s["step"])>=694]
            stages = read("resumed/"+label+"_h2_stages")
            budgets = read("resumed/"+label+"_conservation")
            for prev,r,s in zip([reference]+rows[:-1],rows,steps,strict=True):
                self.assertEqual((r["step"],r[time],r[lo]),(s["step"],s["time_s"],s["time_lo_s"]))
                elapsed = fsum([float(r[time]),float(r[lo]),-float(prev[time]),-float(prev[lo])])
                self.assertEqual(elapsed,float(s["dt_s"]))
            for row in summary:
                if row["run"]==label:
                    actual = measure(steps,stages,budgets,int(row["first"]),717)
                    self.assertEqual(row,dict(run=label,**{k:str(v) for k,v in actual.items()}))
        radiation = read("resumed/radiation")
        self.assertEqual([(int(r["step"]),int(r["g"])) for r in radiation],
                         [(i,g) for i in range(694,718) for g in range(1,7)])
        # Rounded observed envelopes for this short replay, never solver tolerances.
        self.assertLess(max(float(r["diff"])/float(r["scale"]) for r in radiation),3.54e-11)
        self.assertLess(max(float(r["rho"]) for r in rows),1.17e-11)
        self.assertLess(max(abs(float(r["delta_s"])) for r in rows),4.27e-7)

    def test_stage_energy(self):
        steps = read("parent/solver")
        stages = read("parent/h2_stages")
        budgets = read("parent/conservation")
        verify_energy(steps,stages,budgets)
        summary = measure(read("parent/allocations"),stages,budgets,682,693)
        for key,value in read("parent/windows")[0].items():
            self.assertEqual(str(summary[key]),value)
        for field in ("held_erg_s","escaped_erg_s"):
            bad = [dict(stages[0],**{field:"0"}),*stages[1:]]
            with self.assertRaises(ValueError):
                verify_energy(steps,bad,budgets)
        for bad in (stages[1:],stages[::-1]):
            with self.assertRaises(ValueError):
                verify_energy(steps,bad,budgets)

    def test_continuation_inputs(self):
        def manifest(path,first,last):
            lines = (DATA/path).read_text().splitlines()
            entries = [line.split("  ",1) for line in lines]
            self.assertEqual([name for _,name in entries],
                             ["Manifest.toml","config.toml","boundary.toml","provenance.json"]+
                             [f"ck/ck_{i:09d}.h5" for i in range(first,last+1)])
            for digest,_ in entries:
                self.assertRegex(digest,r"^[a-f0-9]{64}$")
            return {name:digest for digest,name in entries}
        parent = manifest("parent/through717.sha256",0,717)
        trial = manifest("trial/through693.sha256",681,693)
        for name in ("Manifest.toml","boundary.toml"):
            self.assertEqual(parent[name],trial[name])
        self.assertNotEqual(parent["config.toml"],trial["config.toml"])
        for row in read("history"):
            name = f"ck/ck_{int(row['step']):09d}.h5"
            self.assertEqual(row["parent_sha"],parent[name])
            self.assertEqual(row["trial_sha"],trial[name])
        measured = read("parent/allocations")
        self.assertEqual([int(r["step"]) for r in measured],list(range(682,718)))
        self.assertEqual({r["provenance"] for r in measured},{parent["provenance.json"]})
        for row in read("parent/windows"):
            steps = [r for r in measured if int(row["first"])<=int(r["step"])<=int(row["last"])]
            self.assertEqual(int(row["steps"]),len(steps))
            self.assertEqual(float(row["wall_s"]),fsum(float(r["wall_s"]) for r in steps))
            self.assertEqual(float(row["bytes_per_step"]),
                             sum(int(r["step_allocated_bytes"]) for r in steps)/len(steps))

    def test_clocks_and_transfer_work(self):
        history = read("history")
        self.assertEqual([int(r["step"]) for r in history],list(range(681,694)))
        for key in ("delta_s","rho","T","u","h2","hd","population"):
            self.assertEqual(float(history[0][key]),0)
        for r in history:
            self.assertEqual(float(r["delta_s"]),fsum([float(r["trial_s"]),float(r["trial_lo_s"]),
                                                 -float(r["time_s"]),-float(r["time_lo_s"])]))
            for key in ("trial_sha","parent_sha"):
                self.assertRegex(r[key],r"^[a-f0-9]{64}$")
        for label,time,lo,dt,n in (("parent","time_s","time_lo_s","dt_s",5),
                                   ("trial","trial_s","trial_lo_s","trial_dt_s",4)):
            steps = read(label+"/solver")
            stages = read(label+"/h2_stages")
            for a,b,s,m,e in zip(history[:-1],history[1:],steps,stages[::2],stages[1::2],strict=True):
                self.assertEqual((s["step"],s["mode"]),(b["step"],"trbdf2"))
                self.assertEqual((s["time_s"],s["time_lo_s"],s["dt_s"]),(b[time],b[lo],b[dt]))
                elapsed = fsum([float(b[time]),float(b[lo]),-float(a[time]),-float(a[lo])])
                self.assertEqual(float(b[dt]),elapsed)
                self.assertEqual((s["rejected_newton"],s["rejected_error"]),("0","0"))
                self.assertEqual((int(s["h2_transfers"]),s["h2_reuses"]),(n,"1"))
                self.assertEqual((m["predictions"],e["predictions"]),("0",str(5-n)))
                for stage,point in ((m,"midpoint"),(e,"endpoint")):
                    self.assertEqual((stage["step"],stage["stage"]),(s["step"],point))
                    for key in ("relative","thermal"):
                        self.assertTrue(0<=float(stage[key])<=1e-6)
                for key in ("newton","gmres"):
                    self.assertEqual(int(m[key])+int(e[key]),int(s[key]))

    def test_radiation_and_energy(self):
        rows = read("radiation")
        self.assertEqual([(int(r["step"]),int(r["g"])) for r in rows],
                         [(s,g) for s in range(681,694) for g in range(1,7)])
        for r in rows:
            self.assertTrue(all(0<=float(r[k])<float("inf") for k in ("diff","flux","scale")))
            if r["step"]=="681":
                self.assertEqual((float(r["diff"]),float(r["flux"])),(0,0))
        for label in ("parent","trial"):
            energy = read(label+"/conservation")
            self.assertEqual([int(r["step"]) for r in energy],list(range(682,694)))
            for r in energy:
                self.assertTrue(all(isfinite(float(v)) for v in r.values()))
                self.assertGreater(float(r["h2_escaped_erg"]),0)

    def test_restarted_step(self):
        w, = read("work")
        state, = read("states")
        end = read("trial/solver")[-1]
        self.assertEqual(w["matched"],"true")
        for key,source in (("step","step"),("niters","newton"),("gmres","gmres"),("dt_used","dt_s")):
            self.assertEqual(w[key],end[source])
        self.assertEqual(int(w["transfers"]),int(end["h2_transfers"])+1)
        for k in state:
            if k.startswith("max_"):
                self.assertEqual(float(state[k]),0)
        energy = read("trial/conservation")[-1]
        self.assertEqual(state["imbalance"],energy["imbalance"])
        self.assertEqual(state["escaped_erg"],energy["h2_escaped_erg"])
