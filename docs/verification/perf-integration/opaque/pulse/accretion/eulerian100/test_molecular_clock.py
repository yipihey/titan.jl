import unittest

from molecular_clock import depletion


def track(values):
    for i,x in enumerate(values,1):
        yield (i,"trbdf2",2*i,1.,1e-7,3000.,x,0.)


class MolecularClockTests(unittest.TestCase):
    def test_fractional_crossings(self):
        # Crossings halfway through steps 2 and 4, including all of 3.
        row, = depletion(track([1.,.75,.5,.25]),(.875,.375))
        self.assertEqual(row[2:9],(3,4,2,6.,12.,18.,2.))
        self.assertEqual(row[-1],.25)

    def test_exact_and_adjacent(self):
        row, = depletion(track([1.,.75,.5]),(.75,.5))
        self.assertEqual(row[5:8],(0.,6.,10.))

    def test_unresolved(self):
        for values in ([1.,.25],[1.,.75],[.5,.25]):
            with self.assertRaises(ValueError):
                list(depletion(track(values),(.75,.5)))
