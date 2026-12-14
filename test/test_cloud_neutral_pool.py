from decimal import Decimal as D, localcontext
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_neutral_pool import balanced, stationary


class NeutralPool(unittest.TestCase):
    def test_conservation_and_currents(self):
        with localcontext() as ctx:
            ctx.prec = 50
            # Check both current signs and detailed balance, including
            # the boundary of the monotonicity proof. Residuals are
            # normalized to the larger gross term, allowing 10 guard digits.
            for scale in map(D, ("1e-15","1","1e17")):
                H, deuterium = 8*scale, D("0.0002")*scale
                K2, Kd = 2*scale, scale
                for k in map(D, ("1","2","5")):
                    h,x,d,y,A = stationary(H,deuterium,D(1),K2,Kd,k,D(1))
                    def close(a,b):
                        self.assertLessEqual(abs(a-b),D("1e-40")*max(abs(a),abs(b)))
                    close(h+2*x+y,H)
                    close(d+y,deuterium)
                    close(h*h,K2*x+A)
                    close(h*d+A,Kd*y)
                    close(k*x*d,h*y+A)
                    if k == 2:
                        u,v = balanced(H,deuterium,K2,Kd)
                        close(x,u)
                        close(y,v)
                        close(h*h,K2*x)
                    else:
                        self.assertGreater(A*(k-2),0)

    def test_reject_outside_domain(self):
        for H,p,Kd in ((1,2,2),(3,1,0),(3,1,1)):
            with self.assertRaises(ValueError):
                stationary(*map(D,(H,p,1,3,Kd,1,1)))


if __name__ == "__main__":
    unittest.main()
