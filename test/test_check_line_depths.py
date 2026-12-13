import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_line_depths import C,H,K,M_H,check_lines


class LineDepths(unittest.TestCase):
    def sample(self,upper,lower,speed,depth):
        # One sphere with n(H2) = 1, width = 1 and radius 1 in cgs.
        # Choose A and wavelength so that the diameter depth at rest
        # equals the population difference including statistical weights.
        A = 4*math.pi**1.5
        state = dict(r=[0,1],u=[0,2*speed],rho=[2*M_H],T=[M_H/K],
                     x_chem_2=[1],Y_nuc_1=[1],Y_nuc_2=[0],
                     h2_pops=[lower,upper]+[0]*61)
        model = [(1,0,A,1,3,(0,2,0,0))]
        reference = dict(step=0,line=1,vu=0,Ju=2,vl=0,Jl=0,
                         tau_systemic=depth,spontaneous_erg_s=H*C*upper*A*4*math.pi/3)
        result = check_lines(state,model,[reference],0)
        self.assertAlmostEqual(result["tau"],depth)
        self.assertAlmostEqual(result["tau_error"],0.)
        self.assertAlmostEqual(result["power_error"],0.)
        return result

    def test_stimulated_emission_and_velocity(self):
        self.assertEqual(self.sample(.25,.75,0,2)["above_one"],1)
        self.assertEqual(self.sample(.25,.75,-1,2/math.e)["above_one"],0)
        self.sample(.75,.25,0,0)
        self.sample(1,0,0,-1)
        self.sample(0,1,0,3)


if __name__=="__main__":
    unittest.main()
