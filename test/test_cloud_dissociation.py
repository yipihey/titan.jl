from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_dissociation import KB, partition, dissociation_constant, predict
from cloud_chemistry import forward


class Dissociation(unittest.TestCase):
    def test_spin_and_excitation(self):
        T = 1200.
        states = [(0.,1.), (KB*T*math.log(3),9.)]
        self.assertAlmostEqual(partition(T,states),4.)
        self.assertEqual(dissociation_constant(T,2.),dissociation_constant(T,1.)/2)
        self.assertRaises(ValueError,partition,-T,states)

    def test_detailed_balance(self):
        T = 2000.
        atoms = 1e9
        molecules = atoms**2 / dissociation_constant(T,1.)
        n = atoms + 2*molecules
        sample = dict(step=10,zone=1,T_K=T,nH_tot=n,xH2=2*molecules/n,neutral=0.,
                      **forward(T,atoms,molecules,0.))
        r = predict(sample,[(0.,1.)],[(0.,2.)])
        self.assertAlmostEqual(r["reverse_eos"]/r["forward"],1.)
        self.assertAlmostEqual(r["net_full"]/r["forward"],.5)
        self.assertAlmostEqual(r["eos_error_over_gross"],0.)


if __name__ == "__main__":
    unittest.main()
