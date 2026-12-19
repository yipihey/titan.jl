import unittest

from check_upstream_mesh import average, FIELDS, verify_pressure


def point(m,t,value):
    return dict(time_s=2.**55,time_lo_s=t,m=m,**{k:value for k in FIELDS})


class MeshWork(unittest.TestCase):
    def test_clipped_time_integral(self):
        # m rises by two units per second then one. The cut selects
        # half a second on either side of a peak at t=1.
        data=[point(1,0,0),point(3,1,4),point(4,2,0)]
        result=average(data,"m",2.,3.5)
        self.assertEqual(result["dt_s"],1.)
        self.assertEqual(result["T"],3.)
        self.assertEqual(average(data,"m",1.,4.)["gravity"],2.)

    def test_repeated_mass(self):
        data=[point(1,0,0),point(3,1,0),point(2,1.5,0),point(4,2,0)]
        with self.assertRaisesRegex(ValueError,"Nonmonotone"):
            average(data,"m",1.,4.)

    def test_pressure(self):
        s=dict(rho=[5.],u=[-1.,-3.])
        verify_pressure(s,1,dict(p=3.,width=0.,mach=2.))
        with self.assertRaisesRegex(ValueError,"pressure"):
            verify_pressure(s,1,dict(p=3.1,width=.01,mach=2.))


if __name__=="__main__":
    unittest.main()
