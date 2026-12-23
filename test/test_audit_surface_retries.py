import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from audit_surface_retries import paired


class SurfaceRetries(unittest.TestCase):
    def test_paired_work(self):
        path = ROOT/"docs/verification/upstream-surface/retries"
        steps = list(paired(path/"upstream.txt",path/"patched.txt"))
        with self.assertRaisesRegex(ValueError,"Different accepted diagnostics"):
            list(paired(path/"upstream.txt",path/"integrated.txt"))
        step,a,b = steps[4]
        self.assertEqual(step["step"],"5045")
        failed = [s for s in a if s["converged"]=="false"]
        self.assertEqual(len(failed),12)
        self.assertEqual({(s["block"],s["row"]) for s in failed},{("124","3")})
        self.assertEqual([sum(int(s["gmres"]) for s in run) for run in (a,b)], [3714,1162])


if __name__ == "__main__":
    unittest.main()
