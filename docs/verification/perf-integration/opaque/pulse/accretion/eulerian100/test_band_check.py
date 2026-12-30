import unittest

from band_check import fit, verify


class InitialBand(unittest.TestCase):
    def setUp(self):
        self.parent = ([0,1,2,3,4], [0,1,4,5,6], [0,-1,1,2,3], [1]*4, [2]*4)
        self.trial = ([0,.9,1.5,2,3,4], [0,1,2,4,5,6], [0,-2,0,1,2,3], [4]*5, [2]*5)

    def test_report_interior_changes(self):
        report = verify(self.parent,self.trial,2,2,3,4)
        self.assertEqual(report["tff_ratio"], .5)
        self.assertEqual(report["max_du_cms"], 1)
        self.assertAlmostEqual(report["max_dm_fraction"], .1)

    def test_reject_wrong_join_and_geometry(self):
        with self.assertRaises(ValueError):
            verify(self.parent,self.trial,2,2,3,3)
        for field, index in ((0,4), (1,2), (1,3), (2,5)):
            self.trial[field][index] += .125
            with self.assertRaises(ValueError):
                verify(self.parent,self.trial,2,2,3,4)
            self.trial[field][index] -= .125

    def test_fit_log(self):
        line = "│   fit = (n = 202, fraction = 0.73, iteration = 15)"
        self.assertEqual(fit(line), (202,.73))
        for text in ("", line+line, line.replace("0.73","1.73")):
            with self.assertRaises(ValueError):
                fit(text)
