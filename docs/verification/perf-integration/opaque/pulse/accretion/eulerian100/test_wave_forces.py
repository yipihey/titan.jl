import math
import unittest
from unittest.mock import patch

from wave_forces import pressure_spacing,measure


class WaveForces(unittest.TestCase):
    @patch("wave_forces.sound_speed",return_value=1.)
    def test_spacing(self,_):
        f={"cv_PtP":[0.,0.]}
        s={"rho":[2.,2.1],"r":[0.,1.,2.],"u":[0.,-1.,-2.]}
        self.assertEqual(pressure_spacing(f,s,0),(1.2,math.ulp(1.2)))
        f.update({"mom_"+name:[value] for name,value in
                  zip(("gravity","pressure","advection","radiation","viscosity","net"),
                      (-1.,2.,0.,0.,0.,1.))})
        result=measure(f,s,1,1.)
        self.assertAlmostEqual(result[3]/result[2],2.)
        self.assertAlmostEqual(result[-1]*result[2],1.26)
        f["mom_net"]=[-1.]
        with self.assertRaisesRegex(ValueError,"force sum"):
            measure(f,s,1,1.)
        s["rho"][0]=1./.6
        with self.assertRaisesRegex(ValueError,"ambiguous"):
            pressure_spacing(f,s,0)
