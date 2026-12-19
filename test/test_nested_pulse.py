import unittest
from math import log, nan
from types import SimpleNamespace
from check_nested_pulse import core_response
from check_pulse_capacity import exchange_slope
from check_pulse_drive import critical, fixed_gas, numerator
from check_pulse_transport import checkpoints, budget


class PulseTransport(unittest.TestCase):
    def test_exchange_slope(self):
        rho=[3e-21,4e-21]
        mass=[2.,3.]
        R=[6.7e7,6.8e7]
        for T in ([80.,175.],[175.,80.]):
            result=exchange_slope(T,rho,mass,R)
            self.assertAlmostEqual(result["gain"]*R[1]*mass[1],R[0]*mass[0])
            def factor(q):
                return exchange_slope([T[0]-q,T[1]+q*result["gain"]],rho,mass,R)["factor"]
            h=1e-3
            slope=(factor(h)-factor(-h))/(2*h*factor(0))
            self.assertAlmostEqual(slope,result["slope"],places=10)
            self.assertGreater(slope*(T[1]-T[0]),0.)

    def test_exchange_symmetry(self):
        result=exchange_slope([150.]*2,[4e-21]*2,[1.]*2,[6.7e7]*2)
        self.assertEqual(result["slope"],0.)
        self.assertEqual(result["outer_cp_share"],0.5)

    def test_bracket(self):
        clocks=[dict(step=k,time_s=t,time_lo_s=lo)
                for k,t,lo in ((9,10.,-1e-16),(12,10.,1e-16),(15,11.,0.))]
        self.assertEqual(checkpoints(clocks,10.),(9,12))
        self.assertEqual(checkpoints(clocks,11.),(15,))
        for t in (0.,9.,11.5,nan):
            with self.subTest(t=t),self.assertRaises(ValueError):
                checkpoints(clocks,t)

    def test_signed_exchange(self):
        s=SimpleNamespace(state=dict(r=[0.,1.,2.,3.]),mass=[1.,2.,3.],
                          frame=dict(cv_heat=[0.,-3.,2.],cv_Q=[0.,2.,-1.],
                                     h2_absorbed=[0.,1.,2.]))
        cells=[dict(mass_g=m,temperature_mass_g_K=m*T,hydrogen=m,molecules=0.,
                    line_erg_s=p,gas_loss_erg_s=p)
               for m,T,p in ((1.,10.,0.),(2.,20.,-1.),(3.,30.,3.))]
        faces={j:dict(power_erg_s=p,error_erg_s=0.) for j,p in enumerate((0.,-1.,5.,-1.))}
        both=budget(s,cells,1,3,faces)
        self.assertEqual(both["T_mass"],26.)
        self.assertEqual(both["conv_heat"],0.)
        self.assertEqual(both["h2_gas_loss"],2.)
        self.assertEqual(both["turbulent"],1.)
        self.assertEqual(budget(s,cells,1,2,faces)["conv_heat"],-6.)
        faces[2]["power_erg_s"]=-5.
        with self.assertRaisesRegex(ValueError,"Convective power"):
            budget(s,cells,2,3,faces)


class PressureOffset(unittest.TestCase):
    def test_rounded_adiabat(self):
        from check_cloud_stress import single
        for jump in (-0.1,0.,0.1):
            rho=[-20.123,-20.123+jump]
            temp=[2.17,2.17+2*jump/3]
            value,error=fixed_gas(dict(logrho=list(map(single,rho)),logT=list(map(single,temp))),0)
            self.assertLessEqual(abs(value),error)

    def test_crossing(self):
        # Gas pressures 1 and 3 with an offset of 1 give a ratio of 2.
        gamma=5/3
        h=log(2)/gamma
        for sign,left,right in ((1,1,3),(-1,3,1)):
            args=(sign*h,left,right,gamma)
            self.assertAlmostEqual(critical(*args),1)
            self.assertAlmostEqual(numerator(*args,1),0)
            self.assertLess(sign*numerator(*args,0),0)
            self.assertGreater(sign*numerator(*args,2),0)

    def test_no_unique_physical_crossing(self):
        for h,outer in ((0,1),(0,3),(1,0.5),(1,1)):
            self.assertIsNone(critical(h,1,outer,5/3))


class CoreResponse(unittest.TestCase):
    def setUp(self):
        self.frame=dict(logrho=[-3,-2,-1,-1,0,1],logT=[2]*6,
                        parcel_drive=[1,1,1,1,1,0],parcel_flux=[0]*6,
                        cv_heat=[0,-2,-4,1,0,-10],h2_line_net=[0,0,0.2,0,0,0])

    def test_fit_excludes_outside_faces_and_shells(self):
        r=core_response(self.frame,5,2)
        self.assertEqual((r["drive_first"],r["drive_last"]),(1,4))
        self.assertEqual((r["rise_first"],r["rise_last"]),(1,2))
        self.assertEqual((r["peak_shell"],r["peak_heat"],r["peak_h2_loss"]),(3,-4,2))

    def test_zero_drive_and_unresolved_density(self):
        self.frame["parcel_drive"][2]=0
        r=core_response(self.frame,5,3)
        for key in ("drive_first","drive_last","rise_first","rise_last"):
            self.assertIsNone(r[key])
        r=core_response(self.frame,5,4)
        self.assertEqual((r["drive_first"],r["rise_first"]),(4,4))

    def test_invalid_probe_or_profile(self):
        for face in (0,5):
            with self.assertRaises(ValueError):
                core_response(self.frame,5,face)
        self.frame["cv_heat"][2]=nan
        with self.assertRaises(ValueError):
            core_response(self.frame,5,2)
