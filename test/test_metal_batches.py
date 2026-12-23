"""Check the recorded Metal tiling and continuous replay evidence without a GPU."""
import csv
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_metal_interval import CLOUD, audit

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
        audit(data,494,497,CLOUD/"through528.sha256")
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

    def test_density_crossing(self):
        data = rows(DATA/"crossing.csv")
        result = audit(data,519,526,CLOUD/"through528.sha256")
        self.assertEqual(result["cpu"]["niters"],result["hybrid"]["niters"])
        self.assertLess(result["max_abs"]["max_K"],1.79e-10)
        self.assertLess(result["max_abs"]["max_xH2"],3.56e-14)
        for row in data:
            self.assertEqual(row["fallbacks"],"0")
            self.assertEqual(int(row["cpu_passes"]),int(row["transfers"])*(2 if row["gpu"]=="true" else 3))

    def test_corrupt_interval(self):
        data = rows(DATA/"interval.csv")
        for key,value in (("clock_delta_s","0"),("reference_sha","bad"),("max_pop","nan"),
                          ("closure","0.001"),("dt_used","1"),("gpu","false")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                audit(data[:-1]+[dict(data[-1],**{key:value})],494,497,CLOUD/"through528.sha256")
