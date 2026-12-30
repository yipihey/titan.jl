import unittest

from pathlib import Path
from radiation_weight import crossing,phase,FIELDS,budget,ledger


def history(*values):
    return [dict(seconds=t,**dict.fromkeys(FIELDS,v)) for t,v in enumerate(values)]


class PulseTiming(unittest.TestCase):
    def test_rise_and_fall(self):
        for series in (history(0,2,4),history(4,2,0)):
            self.assertEqual(crossing(series,"T122",2),(1,0,1))
        for series in (history(0,0),history(0,2,2,4),history(0,3,1)):
            with self.assertRaises(ValueError):
                crossing(series,"T122",2)

    def test_common_amplitude(self):
        # A different endpoint must not move the threshold itself.
        for row in phase(dict(opaque=history(0,4),loose=history(0,8),quarter=history(0,8))):
            self.assertEqual(row["level"],2)
            self.assertEqual(row["shift_s"],-.25)
            self.assertEqual((row["lower_s"],row["upper_s"]),(-1,1))

    def test_saved_work(self):
        folder = Path(__file__).parent/"weight"
        data = budget(folder/"quarter")
        saved, = (r for r in ledger(folder/"budget.csv") if r["label"]=="quarter")
        self.assertEqual({k:str(v) for k,v in data.items()},saved)
        work, = (r for r in ledger(folder/"work.csv") if r["label"]=="quarter")
        rows = ledger(folder/"quarter"/"steps.csv")[:-1]
        self.assertEqual(len(rows),int(work["accepted"]))
        self.assertAlmostEqual(sum(float(r["dt_used"]) for r in rows),float(work["seconds"]))
        for key in ("gmres","transfers"):
            self.assertEqual(sum(int(r[key]) for r in rows),int(work[key]))
