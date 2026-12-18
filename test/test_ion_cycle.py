"""Independent checks on stationary D, D⁺, HD and the signs of the cycles."""
from fractions import Fraction as F
import unittest

from ion_cycle import stationary


class IonCycle(unittest.TestCase):
    def test_closed(self):
        # D⁺/D = 2 and HD/D = 6 on every route.
        x = stationary(*map(F,(90,2,1,3,1,12,2,6,1)))
        self.assertEqual(x,dict(d=10,dp=20,hd=60,neutral_ion=0,neutral_assoc=0,ion_assoc=0))

    def test_directed_current(self):
        # The two direct routes have opposite preferences relative to the ions.
        # Independently enumerate directed trees rooted at each species.
        pool,p,q,u,v,e,f,a,b = map(F,(31,3,2,4,2,9,1,2,5))
        x = stationary(pool,p,q,u,v,e,f,a,b)
        to_d = q*v + (q+u)*(f+b)
        to_dp = p*(f+b) + (p+e+a)*v
        to_hd = p*u + (q+u)*(e+a)
        scale = pool/(to_d+to_dp+to_hd)
        self.assertEqual([x[k] for k in ("d","dp","hd")],
                         [w*scale for w in (to_d,to_dp,to_hd)])
        self.assertGreater(x["neutral_ion"],0)
        self.assertGreater(x["ion_assoc"],0)
        self.assertEqual(x["ion_assoc"]-x["neutral_ion"],p*x["d"]-q*x["dp"])
        self.assertEqual(x["neutral_assoc"]+x["ion_assoc"],b*x["hd"]-a*x["d"])

    def test_reverse_and_close(self):
        # The ion path favours HD/D = 3. Changing only the neutral ratio
        # from 5 to 1 reverses the loop. At 3 it vanishes even if the
        # association ratio differs.
        def current(e):
            return stationary(*map(F,(1,1,1,3,1,e,1,2,1)))
        self.assertGreater(current(5)["neutral_ion"],0)
        self.assertLess(current(1)["neutral_ion"],0)
        self.assertEqual(current(3)["neutral_ion"],0)
        self.assertGreater(current(3)["neutral_assoc"],0)

    def test_absent_route(self):
        with self.assertRaises(ValueError):
            stationary(*map(F,(1,0,1,1,1,1,1,1,1)))


if __name__=="__main__":
    unittest.main()
