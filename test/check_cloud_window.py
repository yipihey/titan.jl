"""Test native cloud replay using a real reference and the first two half steps.

Usage: check_cloud_window.py RUN PIN SERIES START
"""
import csv
import math
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from compare_cloud_window import fallback_count, hd_integral, samples

class Window(unittest.TestCase):
    def test_projected_anchor(self):
        # Present two native steps as a synthetic matched window. The
        # first must match exactly and be excluded from the energy sum.
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp)
            source = trial/"bins-1"
            for k in (start+1,start+2):
                name = f"trial-{k}.h5"
                shutil.copyfile(source/name,dest/name)
            for name in ("cost.csv","radiation.csv"):
                (dest/name).write_text("".join((source/name).read_text().splitlines(keepends=True)[:3]))
            with (source/"sequence.csv").open() as f:
                first,second = list(csv.DictReader(f))[:2]
            first["mode"] = second["mode"] = "trbdf2"
            second["cap_s"] = second["dt_s"]
            def check():
                with (dest/"sequence.csv").open("w") as f:
                    writer = csv.DictWriter(f,fieldnames=first)
                    writer.writeheader()
                    writer.writerows((first,second))
                return list(samples(root,pin,dest,start+1,start+2,0))
            result, = check()
            self.assertEqual(result["escaped_erg"],float(second["escaped_erg"]))
            second["mode"] = "be"
            with self.assertRaisesRegex(ValueError,"integration mode"):
                check()

    def test_fallback_sequence(self):
        count = fallback_count(0,"be_fallback",2,0.)
        self.assertEqual(count,3)
        for remaining in (2,1,0):
            with self.assertRaisesRegex(ValueError,"BE continuation"):
                fallback_count(count,"trbdf2",0,1e-3)
            count = fallback_count(count,"be",0,1e-3)
            self.assertEqual(count,remaining)
        self.assertEqual(fallback_count(count,"trbdf2",0,1e-3),0)

    def test_linear_power(self):
        power = lambda t: {"thin_erg_s":t, "fit_erg_s":4*t-1}
        integrate = hd_integral(power,0)
        self.assertEqual(integrate(power(.25),.25),{"thin":.03125,"fit":-.125})
        self.assertEqual(integrate(power(2),1.75),{"thin":2.,"fit":6.})

    def test_control_and_finer_clocks(self):
        # Allow an earlier end only when explicitly inspecting a prefix.
        paths = root,pin,trial,start,start+1
        ref, = samples(*paths,1,prefix=True)
        half = list(samples(*paths,2,prefix=True))
        self.assertEqual([r["reference_step"] for r in half],[None,start+1])
        self.assertEqual(math.fsum(r["dt_s"] for r in half),ref["dt_s"])
        for key in ("time_s","time_lo_s"):
            self.assertEqual(half[-1][key],ref[key])
        with self.assertRaisesRegex(ValueError,"goal"):
            list(samples(*paths,2))

    def test_reject_corruptions(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)/"bins-2"
            dest.mkdir()
            for name in ("cost.csv","sequence.csv","radiation.csv"):
                lines = (trial/dest.name/name).read_text().splitlines(keepends=True)
                (dest/name).write_text("".join(lines[:3]))
            for i in (start+1,start+2):
                name = f"trial-{i}.h5"
                shutil.copyfile(trial/dest.name/name,dest/name)
            def check():
                return list(samples(root,pin,dest.parent,start,start+1,2))
            self.assertEqual(len(check()),2)
            seq = dest/"sequence.csv"
            with seq.open() as f:
                rows = list(csv.DictReader(f))
            for key in ("time_lo_s","centre_K","dt_s","proposal_s","next_s","cap_s",
                        "goal","rejected_newton","rejected_error"):
                modified = [dict(row) for row in rows]
                modified[0][key]="-1"
                with seq.open("w") as f:
                    w = csv.DictWriter(f,fieldnames=list(rows[0]))
                    w.writeheader()
                    w.writerows(modified)
                with self.subTest(key=key),self.assertRaises(ValueError):
                    check()
            with seq.open("w") as f:
                w=csv.DictWriter(f,fieldnames=list(rows[0]))
                w.writeheader()
                w.writerow(rows[0])
            with self.assertRaises(ValueError):
                check()


if __name__=="__main__":
    root,pin,trial = map(Path,sys.argv[1:4])
    start = int(sys.argv[4])
    unittest.main(argv=[sys.argv[0]])
