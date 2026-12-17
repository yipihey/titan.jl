import unittest
from fractions import Fraction

from cloud_rate_precision import bounds, cancellation, CHANNELS


class RateIntervals(unittest.TestCase):
    def test_edges(self):
        self.assertEqual(bounds(0.,0),(0,0))
        self.assertEqual(bounds(0.5,0),(0.5,0.5+2**-25))
        self.assertEqual(bounds(-1.,0),(-1.,-1.+2**-25))
        self.assertEqual(bounds(2.**-240,-240),(Fraction(2)**-240-Fraction(2)**-265,Fraction(2)**-240))

    def test_cancellation(self):
        f={}
        for key in (*CHANNELS,"net"):
            f["frac_h2_rate_"+key]=[0.]
            f["exp2_h2_rate_"+key]=[0.]
        self.assertFalse(cancellation(f,0)["sign_uncertain"])
        for key,m,e in (("neutral",.75,40.),("hd",-.75,40.),("hm",.5,1.),("net",-.5,1.)):
            f["frac_h2_rate_"+key]=[m]
            f["exp2_h2_rate_"+key]=[e]
        c=cancellation(f,0)
        self.assertTrue(c["sign_uncertain"] and c["opposite"] and c["intersects_net"])
        self.assertEqual(c["ratio"],-1)
        f["exp2_h2_rate_net"]=[30.]
        self.assertFalse(cancellation(f,0)["intersects_net"])


if __name__=="__main__":
    unittest.main()
