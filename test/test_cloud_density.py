import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_density import audit_gravity, bracket_duration, compare, crossings, stored_log
from compare_cloud_forces import Snapshot, check_gravity
from force_window import G


def scan(values, targets):
    frames = ((i, i, {"logrho": list(map(stored_log, v))}) for i, v in enumerate(values))
    return list(crossings(frames, targets, lambda i: max(values[i])))


class DensityCrossings(unittest.TestCase):
    def test_same_high_part_still_advances(self):
        t,dt = 1.e14,2.**-10
        frames = [(0,(t,0.),{"logrho":[0.]}),(1,(t,dt),{"logrho":[1.]})]
        self.assertEqual(list(crossings(frames,[2],lambda i:10**i)),[(2,1)])
        with patch("cloud_density.clock",return_value=(1,t,dt)):
            self.assertEqual(bracket_duration(Path("run"),1,t,t,0.,dt),dt)
            with self.assertRaises(ValueError):
                bracket_duration(Path("run"),1,t,t,0.,2*dt)

    def test_centre_ignores_hotter_exterior_and_rounded_equality(self):
        values = [2000., math.nextafter(3000.,0.), 4100.]
        self.assertEqual(stored_log(values[1]),stored_log(3000.))
        frames = [(i,i,{"logT":[stored_log(t),stored_log(5000.)]}) for i,t in enumerate(values)]
        found = crossings(frames,[3000.,4000.],values.__getitem__,
                          field="logT",select=lambda v:v[0])
        self.assertEqual(list(found),[(3000.,2),(4000.,2)])

    def test_crossing_uses_the_accepted_duration_even_below_one_tick(self):
        start, dt = 1.3694730634526269e14, 0.012129365862297506
        stop = start + dt
        self.assertNotEqual(stop - start, dt)
        with patch("cloud_density.clock",return_value=(358,stop,dt)) as clock:
            self.assertEqual(bracket_duration(Path("run"),358,start,stop),dt)
            clock.assert_called_once_with(Path("run/ck/ck_000000358.h5"))
            for bad in ((357,stop,dt),(358,start,dt),(358,stop,0.),(358,stop,2*dt)):
                clock.return_value = bad
                with self.assertRaisesRegex(ValueError,"clock"):
                    bracket_duration(Path("run"),358,start,stop)

    def test_mass_error_is_separate_from_force_error(self):
        state = dict(r=[0.,1.,2.], m=[0.,1.5,3.])
        frame = dict(mom_gravity=[-G*1.5])
        snap = Snapshot(dict(hydro=dict(gravity="newtonian")), {}, 1., frame, [2.,1.], state)
        with self.assertRaisesRegex(ValueError, "Gravity mismatch"):
            check_gravity(snap, None)
        self.assertEqual(audit_gravity(snap, None), dict(mass_rel=-.25, mass_shell=1,
                         gravity_mismatch_count=1, gravity_first_mismatch=1))
        frame["mom_gravity"] = [-G*2]
        with self.assertRaisesRegex(ValueError, "checkpoint mass"):
            audit_gravity(snap, None)

    def test_equal_time_refinement(self):
        with tempfile.TemporaryDirectory() as tmp:
            roots = [Path(tmp)/name for name in ("base","tight")]
            for root in roots:
                root.mkdir()
                (root/"boundary.toml").write_text("")
                (root/"latest.toml").write_text("step = 9")
            def snap(time,rtol):
                return Snapshot({"solver":{"dterr_rtol":rtol}},{"r":[0.,1.]},time,{},[],{})
            def run(last, steps=(4,7)):
                with patch("cloud_density.snapshot",side_effect=[snap(0.,0.01),snap(1.,0.01),last]), \
                     patch("cloud_density.sample",side_effect=lambda i,s,*args:dict(step=i,time_s=s.time)):
                    return compare(roots,None,1,False,refine_time=True,steps=steps)
            valid = snap(1.,0.005)
            self.assertEqual([r["step"] for r in run(valid)],[4,7])
            for bad in (snap(math.nextafter(1.,0.),0.005), valid._replace(time_lo=2.**-56), snap(1.,0.01),
                        valid._replace(initial={"r":[0.,2.]})):
                with self.assertRaises(ValueError):
                    run(bad)
            for steps in ((4,),(-1,7),(4,10)):
                with self.assertRaises(ValueError):
                    run(valid,steps)

    def test_mixed_solver_and_diffusion_comparison(self):
        with tempfile.TemporaryDirectory() as tmp:
            roots = [Path(tmp)/name for name in ("base","same","low")]
            for root in roots:
                root.mkdir()
                (root/"boundary.toml").write_text("")
                (root/"latest.toml").write_text("step = 2")
            def snap(alpha,other=0):
                return Snapshot({"convection":{"alpha_t":alpha},"other":other},{},1.,{},[],{})
            def run(last):
                with patch("cloud_density.snapshot",side_effect=[snap(1),snap(1),snap(1),last]), \
                     patch("cloud_density.sample",side_effect=lambda i,s,*args:dict(step=i,time_s=s.time)):
                    return compare(roots,None,1,True,steps=(2,1,2))
            self.assertEqual(len(run(snap(.01))),3)
            for bad in (snap(1),snap(-1),snap(.01,1)):
                with self.assertRaises(ValueError):
                    run(bad)

    def test_window_includes_endpoints_and_requires_ordered_clocks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"boundary.toml").write_text("")
            (root/"latest.toml").write_text("step = 8")
            def run(window, times=(0.,1.,2.,3.)):
                snaps = [Snapshot({},{},t,{},[],{}) for t in times]
                with patch("cloud_density.snapshot",side_effect=snaps), \
                     patch("cloud_density.sample",side_effect=lambda i,s,*args:dict(step=i,time_s=s.time)):
                    return compare([root],None,1,False,window=window)
            self.assertEqual([r["step"] for r in run((6,8))],[6,7,8])
            for bounds in ((-1,4),(7,6),(7,9)):
                with self.assertRaises(ValueError):
                    run(bounds)
            with self.assertRaisesRegex(ValueError,"clock"):
                run((6,8),(0.,1.,2.,2.))

    def test_moving_peak_reversal_and_multiple_targets(self):
        values = [(1, .5), (.8, 3), (1.5, .9), (4, 1)]
        self.assertEqual(scan(values, [2, 3, 4]), [(2, 1), (3, 1), (4, 3)])

    def test_rounded_equality_requires_checkpoint(self):
        below = math.nextafter(1e-15, 0)
        self.assertEqual(stored_log(below), stored_log(1e-15))
        self.assertEqual(scan([(below,), (below,), (1e-15,)], [1e-15]), [(1e-15, 2)])

    def test_requires_both_endpoints(self):
        for targets in ([1], [3], [2, 2], [math.inf], [0], []):
            with self.assertRaises(ValueError):
                scan([(1,), (2,)], targets)

    def test_reject_missing_steps_bad_clocks_and_partial_profiles(self):
        first = (0, 0, {"logrho": [0]})
        for step, t, profile in ((2, 1, [1]), (1, 0, [1]), (1, 1, [1, math.nan])):
            with self.assertRaises(ValueError):
                list(crossings([first, (step, t, {"logrho": profile})], [2], lambda i: 10**i))


if __name__ == "__main__":
    unittest.main()
