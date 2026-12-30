import unittest
from isotope_inventory import A, MSUN, inventory


class Inventory(unittest.TestCase):
    def setUp(self):
        self.start = [.75,.125]+[0.]*(len(A)-2)

    def test_deuterium_capture(self):
        # Exact binary values for p + D -> He3.
        after = [.6875,.0625,.0625]+[0.]*(len(A)-3)
        row = inventory([0.,MSUN,2*MSUN],[1.,2.],self.start+after,self.start)
        self.assertEqual(row[4:8],(0.,0.,0.,0.))
        self.assertEqual(row[8:11],(.0625,.125,0.))
        self.assertEqual(row[-2],.1875)

    def test_local_cancellation(self):
        y = self.start[:]
        z = self.start[:]
        y[0] += .03125
        z[0] -= .03125
        row = inventory([0.,MSUN,2*MSUN],[1.,2.],y+z,self.start)
        self.assertEqual(row[0],1)
        self.assertEqual(row[4:8],(.03125,.03125,0.,.0625))

    def test_invalid(self):
        for data in (self.start[1:],[-.1]+self.start[1:],[float("nan")]+self.start[1:]):
            with self.assertRaises(ValueError):
                inventory([0.,MSUN],[1.],data,self.start)
