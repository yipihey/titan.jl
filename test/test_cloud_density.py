import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_density import audit_gravity, crossings, stored_log
from compare_cloud_forces import Snapshot, check_gravity
from force_window import G


def scan(values, targets):
    frames = ((i, i, {"logrho": list(map(stored_log, v))}) for i, v in enumerate(values))
    return list(crossings(frames, targets, lambda i: max(values[i])))


class DensityCrossings(unittest.TestCase):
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
