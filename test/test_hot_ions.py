"""Manufactured mixtures and level sums for the offline H2+ experiment."""
import math
import unittest

from check_hot_ions import balanced, oscillator
from cloud_dissociation import EV, KB


class IonInventory(unittest.TestCase):
    def test_known_root(self):
        # Exact equilibrium with 0.1 neutral HD, 0.05 H-, 0.1 H2+
        # and a non-hydrogen positive charge of 0.2 per H nucleus.
        h,hp,m,hm,mp=0.25,0.2,0.1,0.05,0.1
        e=hp+0.2+mp-hm
        r=dict(nH_tot=1.,nHD=0.1,nDp=0.05,nHep=0.05,nHepp=0.05,
               lnK_H=math.log(hp*e/h),lnK=math.log(h*h/m),
               lnK_Hm=math.log(h*e/hm),lnK_H2p=math.log(h*hp/mp))
        out=balanced(r,1.)
        for key,value in dict(H=h,Hp=hp,H2=2*m,Hm=hm,H2p=2*mp,e=e).items():
            self.assertAlmostEqual(out[key],value,places=14)
        for ratio in (0.,0.1,1.,5.):
            v=balanced(r,ratio)
            self.assertAlmostEqual(sum(v[k] for k in ("H","H2","Hp","Hm","H2p")),0.9)
            self.assertAlmostEqual(v["Hp"]+v["H2p"]/2+0.2,v["e"]+v["Hm"])
        self.assertEqual(balanced(r,0.)["H2p"],0.)

    def test_spectrum(self):
        # Sum the vibrational series explicitly through 50 e-foldings.
        # The discarded relative weight is below exp(-50).
        for t in (300.,3000.,10000.,52000.):
            terms=[]
            high=[]
            for j in range(61):
                for v in range(1+math.ceil(50*t/3305)):
                    energy=j*(j+1)*43+3305*v
                    level=2*(1+2*(j%2))*(2*j+1)*math.exp(-energy/t)
                    terms.append(level)
                    if energy*KB>=2.65066*EV:
                        high.append(level)
            z,tail=oscillator(t)
            self.assertAlmostEqual(z/math.fsum(terms),1.,places=14)
            self.assertAlmostEqual(tail,math.fsum(high)/math.fsum(terms),places=14)


if __name__=="__main__":
    unittest.main()
