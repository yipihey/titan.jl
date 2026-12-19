from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_binding import CHI_H, M_H, ledger


class Binding(unittest.TestCase):
    def test_changing_composition(self):
        # Translation gives -3 erg/g/s. Both ionized fraction and
        # nuclei per gram halve, reducing 8 erg/g to 2 erg/g in 2 s.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"energy.csv"
            path.write_text("step,zone,time_s,T_K,rho,pressure,e,conv,exchange,line,total\n"
                            "1,1,0,4,1,8,20,-4,-2,0,-6\n"
                            "2,1,2,2,1,4,8,-2,-4,0,-6\n")
            def state(n):
                return None,2*(n-1),dict(r=[0.,1.],rho=[1.],T=[4./n],
                    Y_nuc_1=[1./n],Y_nuc_2=[0.],x_chem_1=[8*M_H/(CHI_H*n)])
            with patch("cloud_binding.read",side_effect=[state(1),state(2)]):
                row, = ledger(Path(tmp),path,1,[1,2])
            self.assertEqual(row["temperature"],row["conv"])
            self.assertAlmostEqual(row["H_ion"],row["exchange"])
            self.assertAlmostEqual(row["remainder"],0.)
            self.assertEqual(row["de"],row["total"])
            with self.assertRaises(ValueError):
                list(ledger(Path(tmp),path,1,[1,3]))


if __name__=="__main__":
    unittest.main()
