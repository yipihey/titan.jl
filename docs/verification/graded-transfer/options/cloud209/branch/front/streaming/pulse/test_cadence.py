import unittest

from cadence import FIELDS, decompose


def curve(*pairs):
    return [dict(seconds=t, **dict.fromkeys(FIELDS,y)) for t,y in pairs]


class SamplingTest(unittest.TestCase):
    def test_missed_peak(self):
        ref = curve((0,1),(1,3),(4,1))
        trial = curve((0,1),(4,1))
        for r in decompose(ref,trial):
            self.assertEqual(r["total_abs"],2)
            self.assertEqual(r["sampling_abs"],2)
            self.assertEqual(r["node_abs"],0)
            self.assertEqual(r["sampling_fraction"],-0.5)
            self.assertEqual(r["node_fraction"],0)

    def test_integral_cancellation(self):
        ref = curve((0,1),(1,3),(4,1))
        trial = curve((0,1),(2,3),(4,1))
        for r in decompose(ref,trial):
            self.assertAlmostEqual(r["integral_fraction"],0)
            self.assertAlmostEqual(r["node_abs"],2/3)
            self.assertAlmostEqual(r["sampling_fraction"],-1/6)
            self.assertAlmostEqual(r["node_fraction"],1/6)

    def test_invalid_times(self):
        ref = curve((0,1),(1,2))
        for times in ((0,0,1),(0,2,1),(-1,1),(0,2),(0,0.5)):
            with self.assertRaises(ValueError):
                list(decompose(ref,curve(*[(t,1) for t in times])))


if __name__=="__main__":
    unittest.main()
