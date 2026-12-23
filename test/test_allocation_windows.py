import csv
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from allocation_windows import summarize

DATA = ROOT/"docs/verification/graded-transfer/profile/allocations"


def read(name):
    with (DATA/name).open() as stream:
        return list(csv.DictReader(stream))


class Windows(unittest.TestCase):
    def test_archive(self):
        rows = read("live.csv")+read("dense.csv")
        self.assertEqual(len({r["provenance"] for r in rows}),1)
        expected = read("windows.csv")
        self.assertEqual(len(expected),4)
        dense = [r for r in rows if int(r["step"])>=565]
        self.assertTrue(all(r["h2_transfers"]=="5" and
                            r["rejected_error"]==r["rejected_newton"]=="0" for r in dense))
        for row in expected:
            window = summarize(rows,int(row["first"]),int(row["last"]))
            self.assertEqual({k:str(v) for k,v in window.items()},row)

    def test_reject_incomplete_or_corrupt(self):
        rows = read("dense.csv")[:2]
        first,second = rows
        for data in ([first],[first,first],rows[::-1],[dict(first,step_gc_s="inf"),second]):
            with self.assertRaises(ValueError):
                summarize(data,565,566)
        with self.assertRaises(ValueError):
            summarize(rows,566,565)

    def test_weighted_fraction(self):
        a,b = read("dense.csv")[:2]
        window = summarize([dict(a,wall_s="3",step_gc_s="1"),
                            dict(b,wall_s="7",step_gc_s="0")],565,566)
        self.assertEqual(window["gc_fraction"],0.1)


if __name__=="__main__":
    unittest.main()
