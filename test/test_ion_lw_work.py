"""Test the LW stopping diagnostic where some corrections really are avoidable."""
from pathlib import Path
import tempfile
import unittest

from publish_ion_mesh import track_lw


class LWWork(unittest.TestCase):
    def test_only_failing_equation(self):
        with tempfile.TemporaryDirectory() as root:
            run=Path(root)
            accepted=run/"step-1"
            retry=run/"rejected-1-1"
            accepted.mkdir()
            retry.mkdir()
            fields="row,score,other,force\n"
            # Ties pass. A failing mechanical row vetoes early exit, even
            # if LW is the only failing energy equation.
            (accepted/"newton.csv").write_text(fields+
                "14,1e-4,1e-8,1e-8\n"
                "14,1e-5,2e-8,0\n"
                "14,1e-6,0,2e-8\n"
                "13,2e-8,2e-8,0\n"
                "14,1e-8,0,0\n")
            # A stalled solve may lack a clock and a terminal correction.
            (retry/"newton.csv").write_text(fields+"14,2e-7,0,0\n14,2e-8,0,0\n")
            step=dict(step=1,attempt=2,work=4)
            self.assertEqual(track_lw(run,"m8",[step],[dict(largest=3)]),1)
            self.assertEqual((step["lw_largest"],step["lw_alone"]),(3,1))
            self.assertEqual((step["retry_above"],step["retry_lw_alone"]),(2,2))


if __name__=="__main__":
    unittest.main()
