"""Offline tests of HD matching and endpoint aggregation."""
import unittest

from check_graded_hd import exchange, matched, milestones


def endpoint(step,t,heat=1.,lo=0.):
    return dict(step=step,time_s=t,time_lo_s=lo,T=100.*heat,n_c=5e5+step*1e6,
                xHD=.01/heat,xHD82=0.02,HD=heat,H2=2*heat,
                molecules=1.+2*step,emission=1.5*heat)


class GradedHD(unittest.TestCase):
    def test_native_shells(self):
        cells=[dict(V=2.,nHD=3.,net=2.,j=4.),dict(V=3.,nHD=2.,net=-1.,j=1.)]
        result=exchange(cells,dict(h2_line_net=[-2.,3.]))
        self.assertEqual(result,dict(HD=1.,H2=5.,molecules=12.,emission=11.))
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            exchange(cells,dict(h2_line_net=[float("nan"),1.]))

    def test_brackets(self):
        new=[endpoint(0,1.,2.,-1e-17),endpoint(1,1.,4.,1e-17)]
        exact,linear=matched([endpoint(0,1.,1.,-1e-17),endpoint(1,1.),endpoint(2,2.)],new)
        self.assertEqual((exact["lo"],exact["hi"],exact["T_span"]),(0,0,0.))
        self.assertEqual((linear["weight"],linear["T"],linear["T_min"],linear["T_max"]),
                         (.5,2.,1.,3.))
        self.assertEqual((linear["xHD_min"],linear["xHD_max"]),(-.75,-.5))

    def test_molecule_weighting(self):
        reference=dict(point="linear",solver="example",step=1,logn=6,weight=.5,gas_loss_erg_s=3.)
        rows=[endpoint(0,0.),endpoint(1,1.,2.)]
        result,=milestones(rows,[reference])
        self.assertEqual(result["HD_per_molecule"],.75)
        self.assertEqual(result["total"],4.5)
        self.assertAlmostEqual(result["share_HD"],1/3)
        with self.assertRaisesRegex(ValueError,"H2 power"):
            list(milestones(rows,[dict(reference,gas_loss_erg_s=1.)]))
        with self.assertRaisesRegex(ValueError,"density bracket"):
            list(milestones(rows,[dict(reference,logn=7)]))
