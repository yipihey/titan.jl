"""Check the recorded Metal tiling and continuous replay evidence without a GPU."""
import csv
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1]/"docs/verification/graded-transfer/cloud209/metal/predictor/batches"


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


class MetalBatches(unittest.TestCase):
    def test_moments(self):
        batches = rows(DATA/"batches.csv")
        expected = {(s,n,r) for s in (399,449,494) for n in (209,64,32,16,7) for r in (1,2,3)}
        self.assertEqual(len(batches),len(expected))
        self.assertEqual({tuple(int(r[k]) for k in ("step","nr","pass")) for r in batches},expected)
        reference = {r["step"]:r for r in rows(DATA.parent/"work.csv") if r["label"]=="control"}
        for step in ("399","449","494"):
            group = [r for r in batches if r["step"]==step]
            for key in ("beta","external","sha"):
                self.assertEqual(len({r[key] for r in group}),1)
            self.assertEqual(group[0]["sha"],reference[step]["sha"])
            for r in group:
                t,z,b,n = (int(r[k]) for k in ("nt","nz","nb","nr"))
                inputs = 4*(2*b*z*n+z*n+4*t*z+t+b)
                moments = 2*4*t*z*n
                self.assertEqual(int(r["device"]),inputs+moments+4*t*n*b)
                self.assertEqual(int(r["host"]),inputs+moments+8*(2*b*z*n+z*n))
                self.assertEqual(float(r["compile_s"]),0)

    def test_trajectory(self):
        data = rows(DATA/"interval.csv")
        cpu,gpu = data[:4],data[4:]
        self.assertEqual(len(data),8)
        self.assertEqual(len({r["initial_sha"] for r in data}),1)
        for run,flag in [(cpu,"false"),(gpu,"true")]:
            self.assertEqual([int(r["step"]) for r in run],list(range(494,498)))
            for prev,current in zip(run,run[1:]):
                self.assertEqual(prev["dt_next"],current["dt_used"])
            for r in run:
                self.assertEqual(r["gpu"],flag)
                self.assertLessEqual(float(r["closure"]),1e-6)
                self.assertEqual(r["fallbacks"],"0")
                self.assertEqual(int(r["cpu_passes"]),int(r["transfers"])*(2 if flag=="true" else 3))
        for a,b in zip(cpu,gpu):
            self.assertEqual(a["reference_sha"],b["reference_sha"])
            self.assertEqual(float(a["max_K"]),0)
            self.assertLess(abs(float(b["clock_delta_s"])),1e-6)
            self.assertLess(float(b["max_K"]),1.14e-10)
            self.assertLess(float(b["max_xH2"]),2.46e-14)
