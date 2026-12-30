import unittest

from local_pulse import FIELDS, bracket, peaks


def path(times, values):
    return list(range(210)),times,[{k:[v]*209 for k in FIELDS} for v in values]


class LocalPulseTest(unittest.TestCase):
    def test_bracket(self):
        self.assertEqual(bracket([1,3],2),(0,1,.5))
        self.assertEqual(bracket([1,3],3),(1,1,0.))
        for t in (0,4):
            with self.assertRaises(ValueError):
                bracket([1,3],t)

    def test_interior_peak_and_gap(self):
        a = path([0,2],[0,2])
        b = path([0,1,2],[0,4,2])
        for left,right in ((a,b),(b,a)):
            records = list(peaks(left,right))
            self.assertEqual(len(records),30)
            for first,last,_,metric,value,k,t,u,v,gap,s1,s2 in records:
                self.assertEqual((k,t,gap,s1+s2),(first,1,2,2))
                self.assertEqual(value,.75 if metric=="fraction" else 3)
                self.assertEqual(sorted((u,v)),[1,4])

    def test_zero_and_alignment(self):
        a = path([0,2],[0,0])
        self.assertTrue(all(row[4]==0 for row in peaks(a,a)))
        for b in (path([0,1],[0,0]),path([0,2],[1,0]),path([0,2],[0,-1])):
            with self.assertRaises(ValueError):
                list(peaks(a,b))
