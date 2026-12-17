from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_dissociation import KB, EV, H_LEVELS, partition, dissociation_constant, neutral_mode, predict
from cloud_chemistry import forward


class Dissociation(unittest.TestCase):
    def test_spin_and_excitation(self):
        T = 1200.
        states = [(0.,1.), (KB*T*math.log(3),9.)]
        self.assertAlmostEqual(partition(T,states),4.)
        self.assertEqual(dissociation_constant(T,2.),dissociation_constant(T,1.)/2)
        self.assertRaises(ValueError,partition,-T,states)

    def test_hydrogen_excitation(self):
        self.assertEqual(H_LEVELS[0],(0.,4))
        self.assertEqual(H_LEVELS[1],(13.59843449*EV*.75,16))
        self.assertEqual(len(H_LEVELS),50)
        self.assertEqual(partition(300,H_LEVELS),4.)
        T = 8000.
        sample = dict(step=5,zone=1,T_K=T,nH_tot=1e9,xH2=.001,neutral=0.,
                      **forward(T,9.99e8,5e5,0.))
        r = predict(sample,[(0.,1.)],[(0.,1.)])
        self.assertGreater(r["Z_H"],4.)
        self.assertAlmostEqual(r["reverse_excited_H"]/r["reverse_eos"],r["Z_H"]**2/16)
        sample["neutral"] = r["forward"]-r["reverse_excited_H"]
        check = predict(sample,[(0.,1.)],[(0.,1.)])
        self.assertEqual(check["excited_error_over_gross"],0)
        self.assertGreater(check["eos_error_over_gross"],0)

    def test_detailed_balance(self):
        T = 2000.
        atoms = 1e9
        molecules = atoms**2 / dissociation_constant(T,1.)
        n = atoms + 2*molecules
        sample = dict(step=10,zone=1,T_K=T,nH_tot=n,xH2=2*molecules/n,neutral=0.,
                      **forward(T,atoms,molecules,0.))
        r = predict(sample,[(0.,1.)],[(0.,2.)])
        self.assertAlmostEqual(r["reverse_eos"]/r["forward"],1.)
        self.assertAlmostEqual(r["net_full"]/r["forward"],.5)
        self.assertAlmostEqual(r["eos_error_over_gross"],0.)

    def test_relaxation_slope(self):
        # Perturb molecule number at fixed total nuclei. Use the full rate
        # expression so omitting the H₂ collider derivative is detectable.
        T,H,M,He = 1745.,3e12,4.6e13,7e12
        for K in (1e8,H*H/M,1e12):
            def rate(delta):
                atom = H-2*delta
                parts = forward(T,atom,M+delta,He)
                gross = sum(parts["forward_"+k] for k in ("H","H2","He"))
                return gross*(1-K*(M+delta)/atom**2)
            slope,eq = neutral_mode(T,H,M,He,K)
            # Centred difference of a cubic, with its h² error eliminated.
            def difference(h):
                return (rate(h)-rate(-h))/(2*h)
            h = H/128
            self.assertTrue(math.isclose(slope,(4*difference(h/2)-difference(h))/3,rel_tol=2e-12))
            self.assertTrue(math.isclose((H+2*(M-eq))**2,K*eq,rel_tol=2e-12))
        with self.assertRaises(ValueError):
            neutral_mode(T,H,M,-1.,1e8)

    def test_level_response(self):
        T,atoms,molecules = 1700.,1e11,1e12
        # Some of the hydrogen is outside the reacting neutral pair.
        total = 2*atoms+2*molecules
        sample = dict(step=1,zone=1,T_K=T,nH_tot=total,xH2=2*molecules/total,
                      neutral=0.,**forward(T,atoms,molecules,1e10))
        levels = [(0.,1.)]
        same = predict(sample,levels,levels,level_response=True)
        self.assertEqual(same["delta_xH2_eq"],0.)
        self.assertEqual(same["delta_reverse_fraction"],0.)
        row = predict(sample,levels,[(0.,2.)],dt=1.,level_response=True)
        self.assertEqual(row["delta_reverse_fraction"],-.5)
        self.assertGreater(row["delta_xH2_eq"],0)
        self.assertAlmostEqual(row["xH2_eq_full"]-row["xH2_eq"],row["delta_xH2_eq"])
        for key,z in (("xH2_eq",1.),("xH2_eq_full",2.)):
            m = row[key]*total/2
            h = atoms+2*(molecules-m)
            self.assertGreater(h,0)
            self.assertAlmostEqual(h**2/m/dissociation_constant(T,z),1.)

    def test_endpoint_timescale(self):
        T,H,M,He = 1520.,1.2e11,6.5e12,1e12
        sample = dict(step=280,zone=1,T_K=T,nH_tot=H+2*M,xH2=2*M/(H+2*M),neutral=0.,
                      **forward(T,H,M,He))
        levels = [(0.,38.)]
        row = predict(sample,levels,levels,dt=5e7)
        self.assertTrue(math.isclose(row["dt_over_relaxation"],5e7/row["relaxation_s"]))
        self.assertEqual(row["net_eos"]>0,row["xH2_eq"]>row["xH2"])
        with self.assertRaises(ValueError):
            predict(sample,levels,levels,dt=0.)


if __name__ == "__main__":
    unittest.main()
