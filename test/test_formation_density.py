"""Independent integral, constant flux, reversal and limiter checks."""
from itertools import pairwise
from math import pi, ulp
import unittest

from check_formation_density import analytic, centroid, inverse_area, parabola, polynomial
from check_density_step import peak_group
from compare_cloud_states import shell_volume


class Reconstruction(unittest.TestCase):
    def test_residual_cancellation(self):
        # Equal and opposite residuals have nonzero gross work.
        rad=dict(step=21,shell=3,energy_erg=4.,group=2,gross_erg=6.,relative=1.5)
        stages=[]
        for part in (1,2):
            for g in range(1,7):
                x=(3. if part==1 else -3.) if g==2 else 0.
                stages.append(dict(name="trial",step=21,k=3,g=g,part=part,seconds=1.,
                                   transport=0.,exchange=8.+x,lines=8.,residual=x,work=x,
                                   shell_energy=4.,E=2.,absorption=4.,thermal="true"))
        a,b=peak_group(rad,stages)
        self.assertEqual((a["share"],b["share"]),(.5,.5))
        self.assertEqual((a["relative_shift"],b["relative_shift"]),(-.375,.375))
        with self.assertRaises(ValueError):
            list(peak_group(rad,stages[:-1]))
        with self.assertRaises(ValueError):
            list(peak_group(dict(rad,group=1),stages))
        with self.assertRaises(ValueError):
            list(peak_group(dict(rad,gross_erg=0.),stages))

    def test_stationary_flow(self):
        # Constant speed with equal masses per unit radius. The cell
        # masses are defined without using the reconstruction coordinate.
        r=[0.,1.,1.04,1.7,3.3,3.5,5.]
        d=[(b-a)/shell_volume(a,b) for a,b in pairwise(r)]
        for j in range(2,len(d)-1):
            for v in (-2.,2.):
                flow=4*pi*r[j]**2*v*inverse_area(d,None,r,v,j)
                self.assertAlmostEqual(flow,v)

    def test_volume_moments(self):
        r=[0.,1.,1.2,2.3,4.,6.]
        for degree,scheme in ((1,centroid),(2,parabola)):
            d=[3/(3+degree)*(b**(3+degree)-a**(3+degree))/(b**3-a**3)
               for a,b in pairwise(r)]
            for j in range(2,len(d)-1):
                for v in (-1.,1.):
                    self.assertAlmostEqual(scheme(d,None,r,v,j),r[j]**degree)

    def test_bounds_and_origin(self):
        for r in ([0.,1.,1.01,1.011,4.,7.],[0.,1.,2.,3.,4.,5.]):
            for d in ([1.,1.,1.,1.,1.],[1.,2.,7.,1.,1.],[1.,2.,3.,4.,90.],[60.,9.,3.,2.,1.]):
                for scheme in (centroid,parabola,inverse_area):
                    self.assertEqual(scheme(d,None,r,1.,1),d[0])
                    self.assertEqual(scheme(d,None,r,-1.,4),d[-1])
                    for j in range(1,len(d)):
                        for v in (-1.,1.):
                            x=scheme(d,None,r,v,j)
                            self.assertLessEqual(min(d[j-1:j+1]),x)
                            self.assertLessEqual(x,max(d[j-1:j+1]))
                for i in range(1,len(d)-1):
                    slope,curve=polynomial(d,r,i,True)
                    self.assertGreaterEqual(slope*(slope+2*curve),0.)

    def test_refinement(self):
        # Smooth decreasing analytic profiles on concentric geometric shells.
        rows=list(analytic())
        for name in ("centroid","parabola","inverse_area"):
            for p in (1.5,2.,2.5,3.,4.):
                for v in (-1,1):
                    errors=[abs(row["error"]) for row in rows if row["method"]==name and
                            row["exponent"]==p and row["direction"]==v]
                    if p==2 and name=="inverse_area":
                        # Exact for r^-2 up to rounding in the analytic
                        # shell means and the slope reconstruction.
                        self.assertLess(max(errors),64*ulp(1.))
                    else:
                        self.assertLess(errors[-1],errors[-2]/3)


if __name__=="__main__":
    unittest.main()
