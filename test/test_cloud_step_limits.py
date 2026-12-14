"""One-step comparisons with the gates in 5c940226."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_step_limits import limits


class Limits(unittest.TestCase):
    def pair(self,rho=1e-11,width=1e13,T=8000):
        a = dict(r=[0.,width],T=[T/2],rho=[rho/2],u=[0.,-1.])
        return a,dict(a,T=[T],rho=[rho])

    def test_both_and_legacy(self):
        old,temp,rho = limits(*self.pair())
        self.assertEqual(old,temp)
        self.assertEqual(old,(0.22/math.log(2),1))
        self.assertEqual(rho,(0.35/math.log(2),1))

    def test_expanded_temperature_and_column(self):
        for args in [dict(T=50000),dict(rho=1e-12,width=2e13)]:
            old,temp,rho = limits(*self.pair(**args))
            self.assertIsNone(old[1])
            self.assertEqual((temp[1],rho[1]),(1,1))
        for args in [dict(T=2700),dict(T=50001),dict(rho=0.9e-12,width=1e14),dict(width=1e12)]:
            self.assertEqual(limits(*self.pair(**args)),((math.inf,None),)*3)

    def test_compression_without_heating(self):
        a,b = self.pair()
        a["T"] = b["T"]
        a["rho"] = [b["rho"][0]/100]
        self.assertEqual(limits(a,b),((math.inf,None),(math.inf,None),(0.25,1)))
        for u in (0.,1.):
            b["u"] = [0.,u]
            self.assertEqual(limits(a,b)[2],(math.inf,None))

    def test_moving_grid(self):
        a,b = self.pair()
        b["r"] = [0.,2e13]
        with self.assertRaises(ValueError):
            limits(a,b)


if __name__=="__main__":
    unittest.main()
