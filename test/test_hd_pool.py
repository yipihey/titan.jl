"""Check HD currents against conservation, detailed balance and a driven cycle."""
from fractions import Fraction
import sys
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from hd_pool import response, stationary


class FrozenPool(unittest.TestCase):
    def test_stationary(self):
        # H₂ exchange and association have separate currents. Their
        # sum, including ion exchange, must conserve every D nucleus.
        a,b,c,d,e,f,u,v = map(Fraction,(1,2,3,5,7,11,13,17))
        x,y,z = stationary(a,b,c,d,e,f,u,v)
        self.assertEqual(x+y+z,1)
        self.assertEqual(a*x+d*z,(b+c)*y)
        self.assertEqual((e+u)*x+c*y,(d+f+v)*z)
        self.assertRaises(ValueError,stationary,a,b,c,d,e,f,u,-v)

    def test_balanced_and_driven(self):
        # At nH² / nH2 = K2 the two exchange routes should agree with
        # association. Drive the native cycle by doubling just e.
        row = dict(step=1,T=1000.,nH=1,nH2=1,nD_tot=1,K2=1,KD=1,
                   a=1,b=1,c=1,d=1,e=2,f=1,u=1,v=1,
                   steady_HD=7/18,current=1/9)
        native,*changes = response(row,{"one":1,"two":2})
        self.assertGreater(native["h2_loss"],0)
        self.assertEqual(len(changes),4)
        for sample in changes:
            q = 1 if sample["target"]=="one" else 2
            self.assertEqual(sample["Q_neutral"],q)
            self.assertEqual(sample["Q_ion"],q)
            self.assertEqual(sample["Q_assoc"],q)
            self.assertEqual(sample["xHD"],q/(2+q))
            self.assertEqual(sample["h2_loss"],0.)
        # Holding the same composition away from equilibrium permits a
        # nonzero current under both rate choices.
        row["K2"]=2
        _,forward,reverse=response(row,{"one":1})
        self.assertGreater(forward["h2_loss"],0.)
        self.assertGreater(reverse["h2_loss"],0.)


if __name__=="__main__":
    unittest.main()
