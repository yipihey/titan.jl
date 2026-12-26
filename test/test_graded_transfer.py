import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_graded_transfer import check


class FrozenTransfer(unittest.TestCase):
    def test_two_axis_grid(self):
        root = Path(__file__).resolve().parents[1]/"docs/verification/graded-transfer/grid"
        rows = list(check(root,grid=True))
        with (root/"comparisons.csv").open() as stream:
            self.assertEqual([{k:str(v) for k,v in r.items()} for r in rows],list(csv.DictReader(stream)))
        for axis,count in (("angle",9),("radial",8),("equal",6)):
            group = [r for r in rows if r["axis"]==axis]
            self.assertEqual(len(group),count)
            for r in group:
                self.assertEqual(r["next_rays"],r["rays"]*(1 if axis=="equal" else 2))
                self.assertEqual(r["n"]==r["next_n"],axis=="angle")
                self.assertEqual(r["a"]==r["next_a"],axis=="radial")

    def test_conservative_redistribution(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            with (root/"transfer.csv").open("w") as t, (root/"shells.csv").open("w") as s:
                totals,profile = csv.writer(t),csv.writer(s)
                totals.writerow("step sha n a f niters rays bins escape gap shift L1".split())
                profile.writerow("step n a f i loss".split())
                for n,a,f in ((1,1,2),(1,2,2),(1,4,2),(1,1,4),(2,1,2),(2,2,2),(4,1,2)):
                    key = [438,n,a,f]
                    # Transfer one unit between shells with no surface change.
                    d = int(n>1)
                    totals.writerow([438,"same",n,a,f,3,101*n*a,81,2,0,0,d/2])
                    for i,v in enumerate([3-d,-1+d]+[0]*99,1):
                        profile.writerow(key+[i,v])
            rows = list(check(root))
            self.assertEqual([r["rays"] for r in rows],[202,404])
            for row in rows:
                self.assertEqual(row["escape_difference"],0)
                self.assertEqual(row["shell_L1"],.5)
            with (root/"shells.csv").open("a") as s:
                s.write("438,1,1,2,101,0\n")
            with self.assertRaises(ValueError):
                list(check(root))


if __name__=="__main__":
    unittest.main()
