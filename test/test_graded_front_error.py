"""Independent checks on the moving front controller and sampled throughput."""
import csv
from math import isclose, log, sqrt
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"docs/verification/graded-transfer/options/cloud209/branch/front"
sys.path.insert(0,str(ROOT/"scripts"))
from allocation_windows import summarize
from collapse_clock import curvature
from graded_front_error import split


def read(name):
    with (DATA/name).open() as stream:
        return list(csv.DictReader(stream))


class Front(unittest.TestCase):
    def test_binding_energy_ledgers(self):
        from math import fsum, ulp
        from refinement_cost import stamp
        rows = read("binding/crosscheck.csv")
        self.assertEqual([(r["label"],int(r["bins"])) for r in rows],
                         [(label,n) for label in ("control","trial") for n in (1,2)])
        ref = read("substeps.csv")
        trial = read("binding/substeps.csv")
        self.assertEqual(len(trial),3)
        for a,b in zip(ref[:3],trial,strict=True):
            for field in ("bins","bin","mode","dt_used","niters"):
                self.assertEqual(a[field],b[field])
            for field in ("from","time"):
                self.assertEqual(stamp(a,field),stamp(b,field))
        for r in rows:
            control = r["label"]=="control"
            steps = [s for s in (ref if control else trial) if s["bins"]==r["bins"]]
            def total(key):
                return fsum(float(s[key]) for s in steps)
            ordinary,restored,correction = (float(r[k]) for k in ("ordinary","restored","correction"))
            # Independent 256-bit shell sum vs two-word solver totals.
            # Each substep and both CSV endpoints round to binary64.
            rounding = (len(steps)+2)*ulp(ordinary)
            self.assertLessEqual(abs(fsum([restored,-ordinary,-correction])),rounding)
            self.assertLessEqual(abs(total("dE_tot")-(ordinary if control else restored)),rounding)
            for energy,delta in ((ordinary,0.),(restored,correction)):
                direct = fsum([energy,total("flux_work"),-total("src_net")])
                reported = total("imbalance")+delta-(0. if control else correction)
                self.assertLessEqual(abs(direct-reported),rounding)

    def test_tracer_replay(self):
        from math import fsum
        from refinement_cost import stamp
        control = read("substeps.csv")
        trial = read("tracers/substeps.csv")
        self.assertEqual([(r["bins"],r["bin"]) for r in trial],[("1","1"),("2","1"),("2","2")])
        for a,b in zip(control[:3],trial,strict=True):
            for key in ("from","time"):
                self.assertEqual(stamp(a,key),stamp(b,key))
            for key in ("dt_used","niters","mode","rejected_newton","rejected_error"):
                self.assertEqual(a[key],b[key])
        for row,counts in zip(read("tracers/resolution.csv"),read("tracers/changes.csv"),strict=True):
            steps = [s for s in trial if s["bins"]==row["bins"]]
            self.assertEqual(row["bins"],counts["bins"])
            self.assertEqual(int(counts["changed_trial"]),0)
            self.assertGreater(int(counts["changed_control"]),0)
            self.assertEqual(float(row["imbalance_erg"]),fsum(float(s["imbalance"]) for s in steps))

    def test_storage(self):
        self.check_storage("",(2,4))
        self.check_storage("tracers/",(2,))

    def check_storage(self,prefix,refinements):
        from math import fsum
        from graded_front_storage import TERMS, bands
        rows = [dict(step=769,bins=n,k=k,**dict.fromkeys(TERMS,k))
                for n in refinements for k in range(1,210)]
        expected = list(bands(rows,trial=bool(prefix)))
        with self.assertRaises(ValueError):
            list(bands(rows[:-1],trial=bool(prefix)))
        stored = read(prefix+"storage.csv")
        for ref,r in zip(expected,stored,strict=True):
            for key in ("bins","first","last"):
                self.assertEqual(ref[key],int(r[key]))
            self.assertEqual(float(r["total"]),fsum(float(r[key]) for key in TERMS))
        for n in refinements:
            def delta(key):
                return fsum(float(r[key])*(1 if int(r["bins"])==n else -1)
                            for r in read(prefix+"substeps.csv") if int(r["bins"]) in (n//2,n))
            total = fsum(float(r["total"]) for r in stored if int(r["bins"])==n)
            # Independent ledger rounds each substep before differencing.
            self.assertTrue(isclose(total,delta("dE_tot"),rel_tol=1e-12))
            self.assertTrue(isclose(total+delta("flux_work")-delta("src_net"),
                                    delta("imbalance"),rel_tol=1e-12))
            outer = [r for r in read(prefix+"outer.csv") if int(r["bins"])==n]
            if prefix:
                self.assertTrue(all(float(r["nuclear"])==0 for r in outer))
            self.assertEqual([int(r["k"]) for r in outer],list(range(200,210)))
            for r in outer:
                for key in ("temperature","nuclear","other"):
                    self.assertTrue(isclose(float(r[key]),float(r["end_"+key]),rel_tol=1e-12))

    def test_curvature(self):
        g = 2-sqrt(2)
        row = dict(family="x",before=1,after=3,scale=0,weight=1,rtol=1)
        linear = split(dict(row,mid=1+2*g))
        self.assertLess(linear["linear"],0)
        self.assertEqual(linear["departure"],0)
        self.assertAlmostEqual(split(dict(row,mid=3**g))["signed"],0)
        self.assertAlmostEqual(linear["signed"],(g*log(3)-log(1+2*g))/(3*g))

    def test_peaks(self):
        peaks = read("peaks.csv")
        self.assertEqual(len(peaks),83)
        for r in peaks:
            score = float(r["value"])
            self.assertTrue(isclose(curvature(r),score,abs_tol=1e-11,rel_tol=0))
            self.assertTrue(isclose(abs(split(r)["signed"]),score,abs_tol=1e-11,rel_tol=0))
            self.assertEqual(r["accepted"]=="true",score<=float(r["limit"]))
        for p,w in zip((r for r in peaks if r["accepted"]=="true"),read("allocations.csv"),strict=True):
            self.assertEqual(p["step"],w["step"])
            self.assertEqual(p["dt_s"],w["dt_s"])
            self.assertEqual(p["value"],w["error_estimate"])

    def test_windows(self):
        data = read("allocations.csv")
        for row in read("windows.csv"):
            summary = summarize(data,int(row["first"]),int(row["last"]))
            self.assertEqual({k:float(v) for k,v in row.items()},summary)
            self.assertEqual(summary["h2_transfers"],4*summary["steps"]+5*summary["rejected_error"])

    def test_refinement(self):
        from math import fsum
        from refinement_cost import interval, stamp
        substeps = read("substeps.csv")
        resolutions = read("resolution.csv")
        changes = read("changes.csv")
        self.assertEqual([int(r["bins"]) for r in resolutions],[1,2,4])
        peak, = [r for r in read("peaks.csv") if r["step"]=="769"]
        control = substeps[0]
        a,b = stamp(control,"from"),stamp(control,"time")
        self.assertEqual(peak["dt_s"],control["dt_used"])
        self.assertEqual(peak["value"],control["err_est"])
        previous = float(peak["after"])
        for row in resolutions:
            n = int(row["bins"])
            steps = [r for r in substeps if int(r["bins"])==n]
            self.assertEqual(len(steps),int(row["accepted"]))
            self.assertEqual(stamp(row,"time"),b)
            interval(steps,a[0],b[0],n,tails=(a[1],b[1]),free_dt=float(peak["dt_s"]))
            for key,column in (("escaped_erg","escaped_erg"),("imbalance","imbalance_erg")):
                self.assertTrue(isclose(fsum(float(s[key]) for s in steps),float(row[column]),rel_tol=1e-14))
            if n>1:
                h2, = [r for r in changes if int(r["bins"])==n and r["field"]=="x_chem_2"]
                self.assertEqual(h2["k"],peak["k"])
                self.assertEqual(float(h2["at_peak"])-previous,float(h2["change"]))
                self.assertEqual(abs(float(h2["worst_change"])),float(row["delta_xH2_max"]))
                previous = float(h2["at_peak"])
