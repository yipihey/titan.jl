from pathlib import Path
import unittest

from graded_front import budgets,read
from refinement.check import verify
from retry.report import cost


HERE = Path(__file__).parent


class Replays(unittest.TestCase):
    def test_dyadic_refinement(self):
        folder = HERE/"refinement"
        rows,diffs = verify(folder)
        for name,actual in (("budget",rows),("difference",diffs)):
            for saved,row in zip(read(folder/(name+".csv")),actual,strict=True):
                self.assertEqual({k:float(v) for k,v in saved.items()},row)

    def test_default_rejects_extra_levels(self):
        with self.assertRaises(ValueError):
            list(budgets(HERE/"refinement"))

    def test_retry_accounting(self):
        for k in (119,120):
            folder = HERE/"retry"/str(k)
            control,trial = cost(folder)
            for row,saved in zip((control,trial),read(folder/"cost.csv"),strict=True):
                self.assertEqual({k:str(v) for k,v in row.items()},saved)
            self.assertLess(trial["retries"],control["retries"])
            self.assertLess(trial["transfers"],control["transfers"])
            curves = read(folder/"curves.csv")
            def samples(label):
                return [{k:v for k,v in r.items() if k not in ("label","sha256")}
                        for r in curves if r["label"]==label]
            self.assertEqual(samples("reference"),samples("control"))
            self.assertEqual(samples("control")[-1]["seconds"],samples("trial")[-1]["seconds"])


if __name__=="__main__":
    unittest.main()
