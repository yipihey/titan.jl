import sys
from pathlib import Path
import unittest
from math import fsum, ulp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_ledger import audit,read,verify
from graded_rounding import audit as audit_rounding
from graded_timestep import read as records

ROOT = Path(__file__).resolve().parents[1]/"docs/verification/collapse-clock/ledger"


class LedgerTests(unittest.TestCase):
    def test_representable_energy(self):
        folder = ROOT.parent/"formation/reversal/ledger/rounding"
        results = list(audit_rounding(folder))
        self.assertEqual(len(results),6)
        for r,s in zip(results,records(folder/"summary.csv"),strict=True):
            self.assertEqual(r["mode"],s["mode"])
            for field in r.keys()-{"mode"}:
                self.assertEqual(r[field],float(s[field]))
            self.assertLess(r["trial_gross"],r["gross"])
            self.assertLess(r["response_error"]/r["predicted_abs"],4e-12)
            self.assertLess(r["mass_scale"]/r["initial"],3e-12)

    def test_endpoint_storage(self):
        folder = ROOT.parent/"formation/reversal/ledger"
        data = read(folder/"storage.csv")
        for s,t in zip(data,read(folder/"terms.csv"),strict=True):
            for name in ("step","bins","bin","imbalance"):
                self.assertEqual(s[name],t[name])
            self.assertEqual(s["saved"],t["internal"])
            self.assertEqual(s["raw"],s["saved"])
        for key in ("raw","species","totals","analytic"):
            changes = [fsum(r["imbalance"]+(r[key]-r["saved"]) for r in data if r["bins"]==n)
                       for n in (1,2,4)]
            self.assertTrue(0 < changes[0] < changes[1] < changes[2])

    def test_reversal(self):
        folder = ROOT.parent/"formation/reversal/ledger"
        rows = list(audit(folder,[835,836]))
        self.assertEqual(rows,read(folder/"summary.csv"))
        self.assertEqual(len(rows),14)
        for bins in (1,2,4):
            group = [r for r in rows if r["bins"]==bins]
            share = sum(r["outer_unsigned"] for r in group)/sum(r["unsigned"] for r in group)
            self.assertGreater(share,0.87)
        with self.assertRaises(ValueError):
            list(audit(folder,[835,837]))

    def test_reference_probe(self):
        rows = read(ROOT/"reference.csv")
        self.assertEqual(len(rows),606)
        for r,s in zip(rows,read(ROOT/"shells.csv"),strict=True):
            for name in ("step","bins","bin","k","T","spacing","nd","nu"):
                self.assertEqual(r[name],s[name])
            self.assertEqual(r["shift_spacing"]/r["spacing"],ulp(r["v"])/ulp(r["u"]))
            # Observed bounds for these two archived evaluations only.
            self.assertLessEqual(abs(r["u"]-s["e"]),2*ulp(r["u"]))
            self.assertLess(abs(r["error_ulps"]),2.22)
            if r["k"]>=92:
                self.assertEqual(r["u"],s["e"])
                self.assertEqual(r["spacing"],128*r["shift_spacing"])
                self.assertLess(r["down"],0)
                self.assertGreater(r["up"],0)
        outer = [r for r in rows if r["k"]>=92]
        self.assertEqual(len(outer),60)
        for names,hits in [(("nd","nu"),2),(("snd","snu"),104)]:
            self.assertEqual(sum(r[n]==1 for r in outer for n in names),hits)

    def test_replay(self):
        summaries = list(audit(ROOT))
        self.assertEqual(summaries,read(ROOT/"summary.csv"))
        self.assertEqual(len(summaries),6)

    def test_corrupt_shell_and_balance(self):
        t = read(ROOT/"terms.csv")[0]
        c = read(ROOT/"488.csv")[0]
        rows = read(ROOT/"shells.csv")[:101]
        for change in (dict(k=3),dict(mid=1e45),dict(nu=3),dict(up=0),dict(radiation=float("nan"))):
            with self.assertRaises(ValueError):
                verify(t,c,[dict(rows[0],**change),*rows[1:]])
        with self.assertRaises(ValueError):
            verify(dict(t,internal=-t["internal"]),c,rows)


if __name__=="__main__":
    unittest.main()
