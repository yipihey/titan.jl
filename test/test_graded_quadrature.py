from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_quadrature import compare, read

DATA = ROOT/"docs/verification/graded-transfer/cloud209"


class TestQuadrature(unittest.TestCase):
    def test_frozen_cloud(self):
        results = list(compare(DATA))
        self.assertEqual(len(results),3*3*(6+6+8))
        self.assertEqual(list(read(DATA/"contrast.csv")),
                         [{k: str(v) for k,v in r.items()} for r in results])
        # Explicitly check the central gas change against the raw shell losses.
        first = {int(r["f"]):float(r["gas_loss"]) for r in read(DATA/"shells.csv")
                 if (r["step"],r["a"],r["i"])==("449","1","1")}
        coarse, = [r for r in results if (r["step"],r["axis"],r["field"],r["a"],r["f"])
                   ==(449,"frequency","gas_loss",1,1)]
        self.assertEqual(coarse["frac_shell"],1)
        self.assertEqual(coarse["frac_change"],abs(first[1]-first[4])/max(abs(first[1]),abs(first[4])))

    def test_missing_shell_and_mixed_checkpoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            shells,transfers = [(DATA/name).read_text().splitlines()
                                for name in ("shells.csv","transfer.csv")]
            (root/"transfer.csv").write_text("\n".join(transfers))
            (root/"shells.csv").write_text("\n".join(shells[:-1]))
            with self.assertRaises(ValueError):
                list(compare(root))
            (root/"shells.csv").write_text("\n".join(shells))
            transfers[1] = transfers[1].replace(",",",bad",1)
            (root/"transfer.csv").write_text("\n".join(transfers))
            with self.assertRaises(ValueError):
                list(compare(root))
