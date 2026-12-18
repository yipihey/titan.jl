"""Negative controls for reconstructing TR-BDF2 gas retries from solver returns."""
import unittest

from check_precision_newton import C2, GAMMA, stage_blocks, verify_gas


def attempt(h,tr,bdf):
    return ([dict(theta=.5,dt=GAMMA*h)]*tr+
            [dict(theta=1.,dt=C2*h)]*bdf)


class Trace(unittest.TestCase):
    def test_repeated_midpoint(self):
        trace=attempt(4.,3,0)+attempt(2.,3,0)+attempt(1.,2,1)
        self.assertEqual(stage_blocks(trace,(2,1),1.,2,3),
                         [("attempt1_TR",3),("attempt2_TR",6),("attempt3_TR",8),("attempt3_BDF",9)])
        for invalid in (trace[1:],trace[:-1],trace+trace[-1:],trace[:3]+trace[:3]+trace[6:]):
            with self.assertRaises(ValueError):
                stage_blocks(invalid,(2,1),1.,2,3)

    def test_fresh_endpoint(self):
        trace=attempt(2.,1,6)+attempt(1.,2,2)
        self.assertEqual(stage_blocks(trace,(2,2),1.,1,3),
                         [("full_TR",1),("full_BDF",4),("fresh_BDF",7),("half_TR",9),("half_BDF",11)])
        with self.assertRaises(ValueError):
            stage_blocks(trace,(2,2),1.,0,3)

    def test_combined_energy(self):
        row=dict(temperature=0.,combined="true",gas=-2.,dt=1.,energy=2.,tol=1.,ratio=1.,
                 ok="true",E1=1.,E2=1.,E3=0.,E4=0.,E5=0.,E6=0.)
        verify_gas(row)
        for invalid in (dict(row,E2=2.),dict(row,combined="false"),dict(row,ok="false")):
            with self.assertRaises(ValueError):
                verify_gas(invalid)


if __name__=="__main__":
    unittest.main()
