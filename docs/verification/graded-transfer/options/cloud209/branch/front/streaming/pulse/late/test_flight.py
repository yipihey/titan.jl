import unittest
from flight import falling


class Crossings(unittest.TestCase):
    def test_irregular_clock_and_plateau(self):
        rows = [dict(seconds=t,L=y) for t,y in [(0,1),(1,4),(5,2),(6,2),(9,0)]]
        self.assertEqual(falling(rows,"L",3),(3,1,5))
        self.assertEqual(falling(rows,"L",2),(5,1,5))

    def test_unbracketed_or_multiple(self):
        for values in ([1,2,3],[3,0,4,0]):
            rows = [dict(seconds=i,L=y) for i,y in enumerate(values)]
            with self.assertRaises(ValueError):
                falling(rows,"L",1)


if __name__=="__main__":
    unittest.main()
