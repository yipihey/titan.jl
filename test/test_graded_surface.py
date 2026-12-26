from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_surface import candidate,check_criterion,momentum
from graded_ledger import read
from force_window import TERMS
from math import fsum


class SurfaceTests(unittest.TestCase):
    def test_dense_history(self):
        folder = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/quarter/sonic/dense"
        rows = read(folder/"history.csv")
        for nz,start,end,reports in ((101,636,673,37),(137,634,662,29),(209,641,696,0)):
            grid = [r for r in rows if r["nz"]==nz]
            self.assertEqual([r["step"] for r in grid],list(range(start,end+1)))
            self.assertEqual(sum(r["reported"] for r in grid),reports)
            for r in grid:
                self.assertEqual(r["formed"],1)
                self.assertEqual(r["faces"],r["sonic"]-r["sub"])
                self.assertEqual(r["in_search"],r["sonic_Rsun"]<=r["limit_Rsun"])
                self.assertEqual(r["reported"],r["faces"]<=6 and r["span"]>0.5)
                self.assertEqual(r["gravity"],-1)
                self.assertGreaterEqual(r["net_absolute"],abs(r["net"]))
                self.assertEqual(abs(fsum(r[k] for k in TERMS[:-1])-r["net"]),r["closure"])
                self.assertGreater(r["density_rate"],0)
                self.assertLess(r["core_Rsun"],r["slow_Rsun"])

    def test_smooth_infall(self):
        z = [dict(u=-i/6,cs=1.,rho=2e-4,xH2=0.25,T=1.,r=i) for i in range(1,9)]
        cross = candidate(z)
        self.assertEqual((cross["sub"],cross["sonic"]),(2,7))
        self.assertLess(cross["local"],0.5)
        self.assertGreater(cross["span"],0.5)
        off = dict(has_protostar=0,j_surface=1,R_accretion_shock="NaN")
        self.assertFalse(check_criterion(z,cross,off))
        z[0]["xH2"]=0.24
        with self.assertRaises(ValueError):
            check_criterion(z,cross,off)
        on = dict(has_protostar=1,j_surface=6,R_accretion_shock=6)
        self.assertTrue(check_criterion(z,cross,on))
        far = z[:1]+[z[1]]*7+z[2:]
        self.assertFalse(check_criterion(far,candidate(far),off))
        for r in z:
            r.update(u=0.,rho=0.01)
        dense = dict(has_protostar=1,j_surface=8,R_accretion_shock="NaN")
        self.assertTrue(check_criterion(z,candidate(z),dense))

    def test_mass_loading(self):
        frame = {"mom_"+k:[v] for k,v in dict(gravity=-1.,pressure=1.,radiation=0.,
                                               viscosity=0.,advection=-1.,net=-1.).items()}
        def state(m,u):
            return [dict(r=1,m=m,u=u),dict(r=2,m=2*m,u=u)]
        result = momentum(state(2,-2),state(1,-2),frame,2,1.)
        self.assertEqual(result["velocity_rate"],0.)
        self.assertEqual(result["loading_rate"],-1.)


if __name__=="__main__":
    unittest.main()
