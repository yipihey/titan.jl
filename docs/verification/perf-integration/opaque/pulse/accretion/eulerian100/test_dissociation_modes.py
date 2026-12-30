import unittest

from dissociation_modes import intervals


def sample(i,rho,dt=1,mode="trbdf2"):
    return i,mode,dt,2.,rho,1000.,.1,.01


class CollapseIntervals(unittest.TestCase):
    def test_unequal_steps_and_fallback(self):
        data = [sample(1,1),sample(2,4,6),sample(3,8,3,"be_fallback"),
                sample(4,32,1,"be"),sample(5,128,4)]
        a,b = intervals(data,(2,16,64))
        self.assertEqual(a[2:7],[3,4,2,2,1])
        self.assertEqual(a[7:11],[1.,4,4,1.])
        self.assertEqual(a[-3:],[3,10,6.5])
        self.assertEqual(b[-3:],[0,5,2.5])

    def test_first_passage_and_recrossing(self):
        data = [sample(i,r) for i,r in enumerate((1,2,1,2,4,8),1)]
        a, = intervals(data,(2,4))
        self.assertEqual(a[2:5],[3,5,3])
        self.assertEqual(a[-1],3)

    def test_bad_histories(self):
        for data in ([sample(1,2)], [sample(1,1),sample(3,2)],
                     [sample(1,1),sample(2,4),sample(3,5)],
                     [sample(1,1),sample(2,2,mode="unknown")],
                     [sample(1,1),sample(2,2),sample(3,float("nan"))]):
            with self.assertRaises(ValueError):
                list(intervals(data,(2,4)))
