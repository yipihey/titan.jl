"""Independent limiting cases of the endpoint gravity analysis."""
import math
import unittest

from check_accretion_gravity import G, shell_jump, split_mass


class ShellTests(unittest.TestCase):
    def test_uniform_sphere(self):
        # g=k*r so the mean potential is a constant plus k <r²>/2.
        def mean_square(a,b):
            return (3/5)*(b**5-a**5)/(b**3-a**3)

        gas,halo = 5.,2.
        k = 4*math.pi/3*G*(gas+halo)
        for a,b,c in ((0.,2.,3.),(2.,3.,4.)):
            mass = 4*math.pi/3*gas*a**3
            jump = shell_jump(a,b,c,mass,gas,gas,halo)
            expected = k*(mean_square(b,c)-mean_square(a,b))/2
            self.assertAlmostEqual(jump/expected,1.,places=13)

    def test_central_mass(self):
        # In the test-particle limit phi=-GM/r.
        def mean_inverse(a,b):
            return 1.5*(b*b-a*a)/(b**3-a**3)

        result = shell_jump(1.,2.,4.,3.,0.,0.,0.)
        expected = 3*G*(mean_inverse(1.,2.)-mean_inverse(2.,4.))
        self.assertAlmostEqual(result/expected,1.,places=13)
        with self.assertRaises(ValueError):
            shell_jump(0.,2.,4.,3.,0.,0.,0.)

    def test_logarithmic_grid(self):
        edges = [1.,2.,4.,8.]
        for p,expected in ((0.,[1.,8.,64.]),(3.,[1.,1.,1.]),(4.,[4.,2.,1.])):
            parts = split_mass(edges,sum(expected),p)
            for value,goal in zip(parts,expected,strict=True):
                self.assertAlmostEqual(value/goal,1.,places=13)


if __name__=="__main__":
    unittest.main()
