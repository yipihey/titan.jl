"""Recompute the work decomposition and check the actual paired stage histories."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

root = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/"scripts"))
from cloud_line_work import work, trace, records, window

data = root/"docs/verification/z19-gravity-time/line-work"


def formatted(rows):
    return [{k:"" if v is None else str(v) for k,v in r.items()} for r in rows]


class LineWork(unittest.TestCase):
    def setUp(self):
        self.history = {r["step"]:r for r in work(data,235,268)}

    def test_steps(self):
        self.assertEqual(formatted(self.history.values()),list(records(data/"work.csv")))
        row = self.history[266]
        self.assertEqual((row["midpoint"],row["endpoint"],row["newton_per_solve"]),(17,17,109/34))
        self.assertEqual(row["extra_calls"],0)
        self.assertGreater(self.history[253]["extra_calls"],0)
        with self.assertRaises(ValueError):
            list(work(data,234,268))

    def test_trace(self):
        rows = list(trace(data,self.history,1e-6))
        self.assertEqual(formatted(rows),list(records(data/"trace.csv")))
        self.assertEqual(len(rows),8)
        closure = list(records(data/"closure.csv"))
        for row,accepted in zip(rows,closure,strict=True):
            for key in ("step","trial","stage","solves"):
                self.assertEqual(str(row[key]),accepted[key])
            for key in ("thermal","relative"):
                self.assertEqual(row["final_"+key],accepted[key])
                self.assertLessEqual(float(accepted[key]),1e-6)

    def test_typed_predictor(self):
        # Compare the uninstrumented solver against the independent trace.
        # The timing and allocation columns depend on the host.
        native = data/"typed"
        counts = {}
        for actual,accepted,observed in zip(records(native/"closure.csv"),records(data/"closure.csv"),
                                            records(data/"trace.csv"),strict=True):
            self.assertEqual({k:actual[k] for k in accepted},accepted)
            for key in ("newton","gmres","predictions","first_thermal"):
                self.assertEqual(actual[key],observed[key])
            self.assertEqual(actual["thermal_zone"],observed["final_zone"])
            pair = actual["step"],actual["trial"]
            counts[pair] = counts.get(pair,0)+int(actual["predictions"])
        for case,expected in zip(records(native/"comparison.csv"),records(data/"comparison.csv"),strict=True):
            for key in expected.keys()-{"wall_s","compile_s","bytes"}:
                self.assertEqual(case[key],expected[key],key)
            n = counts.pop((case["step"],case["trial"]))
            self.assertEqual(int(case["predictions"]),n)
            self.assertEqual(n>0,case["trial"]=="true")
        self.assertFalse(counts)

    def test_split(self):
        half = data/"half"
        self.assertEqual([r["gas_solves"] for r in window(half,1e-6,predict=False)],[24,26])
        with self.assertRaises(ValueError):
            list(window(half,1e-6,predict=True))
        steps = list(records(half/"sequence.csv"))
        reference = next(records(data/"comparison.csv"))
        self.assertEqual(len(steps),2)
        for key in ("time_s","time_lo_s"):
            self.assertEqual(steps[-1][key],reference[key])
        for step in steps:
            self.assertEqual(float(step["dt_s"])*2,float(reference["dt"]))
            rows = [r for r in records(half/"iterations.csv") if r["step"]==step["step"]]
            self.assertEqual([r["theta"] for r in rows if r["accept"]=="true"],["0.5","1.0"])
            self.assertTrue(all(r["mixed_input"]=="false" for r in rows))
            self.assertEqual(sum(int(r["niters"]) for r in rows),int(step["accepted_newton"]))
            self.assertEqual(sum(int(r["gmres"]) for r in rows),int(step["gmres"]))

    def test_detect_changed_history(self):
        original = list(records(data/"iterations.csv"))
        for edit in (dict(signed="0"),dict(accept="true"),dict(mixed_input="true"),
                     dict(mixed_next="true"),dict(niters="0"),dict(gmres="0")):
            def changed(path):
                if path.name=="iterations.csv":
                    return [original[0]|edit,*original[1:]]
                return records(path)
            with self.subTest(edit=edit),patch("cloud_line_work.records",changed),self.assertRaises(ValueError):
                list(trace(data,self.history,1e-6))


if __name__=="__main__":
    unittest.main()
