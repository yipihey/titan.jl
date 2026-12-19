"""Run with python3 -B test/test_force_window.py."""

from pathlib import Path
import sys
import math
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from force_window import G, measure, windows
from compare_cloud_forces import Snapshot, check_gravity, halo_mass, shared_faces, through_radius
from abn02_density import shell_particles, particles_in_shell


class ForceWindowTest(unittest.TestCase):
    def setUp(self):
        self.step = dict(step="1", t_s="2", dt_s="1", rho_c="1", T_c="100")
        self.fields = dict(
            logrho=(0., 0., -1.), logm_o=(0., 1., 2.), logr_o=(0., 1., 2.),
            cv_mach=(0., 0.1, 0.2), mom_gravity=(-1., -1., float("nan")),
            mom_pressure=(2., -1., float("nan")), mom_net=(1., -2., float("nan")),
            mom_radiation=(0.,)*3, mom_viscosity=(0.,)*3, mom_advection=(0.,)*3,
        )

    def test_nested_faces(self):
        self.assertEqual(shared_faces([0, 1, 3], [0, 1, 2, 3]), [0, 1, 3])
        for r in ([0, 1, 2], [0, 0.5, 3], [0, 1, 1, 3], [0, 2, 1, 3]):
            with self.assertRaises(ValueError):
                shared_faces([0, 1, 3], r)

    def test_density_integral(self):
        # At r=1 take n=1 and integrate to r=2, including the logarithmic case.
        for outer, integral in [(1, 7/3), (1/4, 1), (1/8, math.log(2)), (2, 15/4)]:
            self.assertAlmostEqual(shell_particles(1, 2, 1, outer)/(4*math.pi), integral)

    def test_arbitrary_shell_across_density_knots(self):
        # Uniform to r=1, then r^-2 to 2, then a constant outer plateau.
        p = [(1.,1.),(2.,.25),(4.,.25)]
        for a,b,value in [(0.,.5,.125/3),(.5,3.,.875/3+1+19/12),(1.25,1.75,.5)]:
            self.assertAlmostEqual(particles_in_shell(a,b,p)/(4*math.pi),value)
        for a,b in ((1,1),(-1,1),(3,5)):
            self.assertRaises(ValueError,particles_in_shell,a,b,p)

    def test_halo_integral(self):
        # Constant-density core to r=1, then ρ=r^-3 out to r=2.
        halo = dict(r_tab=[1.,2.],rho_tab=[1.,1/8])
        self.assertEqual(halo_mass(None,1.5),0)
        for r in (0.5,1.,1.5,2.,3.):
            expected = min(1.,r)**3/3+math.log(max(1.,min(r,2.)))
            self.assertAlmostEqual(halo_mass(halo,r)/(4*math.pi),expected)
        with self.assertRaises(ValueError):
            shell_particles(1,2,1,1,stop=3)

    def test_gravity_and_missing_halo(self):
        state = dict(r=[0.,1.,2.,3.])
        cfg = dict(hydro=dict(gravity="newtonian"))
        frame = dict(mom_gravity=[-G*2,-G*6/4])
        snap = Snapshot(cfg, {}, 0., frame, [2.,4.,6.], state)
        check_gravity(snap,None)
        with self.assertRaisesRegex(ValueError,"Gravity mismatch"):
            check_gravity(snap,dict(r_tab=[1.,2.],rho_tab=[1.,1.]))

    def test_uniform_shell_gravity(self):
        # rho = 1, interface at 1, mean r² equal to 3/5 and 93/35.
        # Analytic pressure drop = (2πG/3) Δ<r²>.
        mass = [4*math.pi/3,28*math.pi/3]
        g = -4*math.pi*(2*math.pi*G/3)*(93/35-3/5)/(sum(mass)/2)
        state = dict(r=[0.,1.,2.],rho=[1.,1.])
        hydro = dict(gravity="newtonian",gravity_weight="shell",compatible_gravity_work=True)
        snap = Snapshot(dict(hydro=hydro),{},0.,dict(mom_gravity=[g]),mass,state)
        check_gravity(snap,None)
        hydro["compatible_gravity_work"] = False
        with self.assertRaisesRegex(ValueError,"compatible work"):
            check_gravity(snap,None)
        hydro["gravity_weight"] = "node"
        with self.assertRaisesRegex(ValueError,"Gravity mismatch"):
            check_gravity(snap,None)
        hydro["gravity_weight"] = "unknown"
        with self.assertRaisesRegex(ValueError,"Unknown gravity weight"):
            check_gravity(snap,None)

    def test_same_radius_budget(self):
        state = dict(r=[0.,1.,10.,100.], u=[0.,3.,-4.,5.],
                     T=[1.,2.,3.], x_chem_2=[0.,0.5,0.])
        snap = Snapshot({}, {}, 2., self.fields, [1.,9.,90.], state)
        row = through_radius(snap,2)
        # Full first dual at r=1, only half of shell 2 at r=10.
        self.assertEqual(row["gravity_magnitude_erg"],5+45)
        self.assertEqual(row["mass_g"],10)
        self.assertEqual(row["T_mass_K"],1.9)
        self.assertEqual(row["xH2_mass"],0.45)
        self.assertEqual(row["u_outer_cm_s"],-4)
        self.assertEqual(row["net"],(5-90)/50)
        self.assertEqual(row["pressure"],(10-45)/50)
        self.assertEqual(row["net_absolute"],(5+90)/50)
        self.assertEqual(row["pressure_interior"],10/50)
        self.assertEqual(row["pressure_boundary"],-45/50)
        # The force sample is shared. Its weight must not include gas
        # from the adjacent shell outside the selected volume.
        self.assertEqual(row, through_radius(snap._replace(mass=[1.,9.,900.]),2))
        for n in (0,3):
            with self.assertRaises(ValueError):
                through_radius(snap,n)

    def test_pressure_surface_term(self):
        # Gas pressures are 7, 3 and 2. Dual masses are 4π and 8π.
        # At the second face, 6/16 of its momentum belongs inside r=2.
        state = dict(r=[0.,1.,2.,3.],u=[0.]*4,T=[1.]*3,x_chem_2=[0.]*3)
        fields = dict(self.fields,mom_pressure=[4.,2.],mom_net=[3.,1.])
        snap = Snapshot({}, {}, 2., fields, [2*math.pi,6*math.pi,10*math.pi], state)
        row = through_radius(snap,2)
        mean = (7+7*3)/8
        surface = (10*3+6*2)/16
        self.assertAlmostEqual(row["mean_minus_surface_dyn_cm2"],mean-surface)

    def test_interior_dual_moments(self):
        inner = measure(self.fields, self.step, shells=2)
        contour = measure(self.fields, self.step, 0.5)
        self.assertEqual(contour, dict(inner, fraction=0.5))
        self.assertEqual(inner["net"], 1.)
        whole = measure(self.fields, self.step, shells=3)
        # The two interior weights are 1*(10-0)/2 and 10*(100-1)/2.
        self.assertEqual(whole["pressure"], (10 - 495) / 500)
        self.assertEqual(whole["net"], (5 - 990) / 500)
        self.assertEqual(whole["net_absolute"], (5 + 990) / 500)

    def test_fixed_radius_with_changing_density(self):
        other = dict(self.fields, logrho=(0., -1., -1.))
        rows = list(windows([(self.fields, self.step), (other, self.step)], [2, 3]))
        self.assertEqual(rows[:2], rows[2:])
        other["logr_o"] = (0.1, 1., 2.)
        with self.assertRaisesRegex(ValueError, "same grid"):
            list(windows([(self.fields, self.step), (other, self.step)], [2]))

    def test_invalid_selections(self):
        for selection in ({}, {"shells": 1}, {"shells": 4}, {"shells": 2, "fraction": 0.5}):
            with self.assertRaises(ValueError):
                measure(self.fields, self.step, **selection)


if __name__ == "__main__":
    unittest.main()
