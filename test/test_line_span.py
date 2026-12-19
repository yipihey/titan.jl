"""Run with PYTHONPATH=scripts:test python3 -B test/test_line_span.py."""
import unittest

from check_line_span import differences, profiles


class LineSpan(unittest.TestCase):
    def test_fixed_face_is_one_based_and_includes_origin(self):
        def cells(mass):
            return [dict(shell=j,r_cm=j,T=2.,rho=1.,u_outer=-1.,x_chem_2=.1,mass_msun=m)
                    for j,m in enumerate(mass,1)]
        rows = list(differences(cells([1.,2.]),cells([.5,2.]),cells([1.5,4.]),.25,2))
        self.assertEqual(rows[-1],dict(field="mass_msun",shell=1,r_cm=1,base=1.,
                                       estimate=.75,sup=.25,bracket_span=1.))

    def test_profile_requires_both_clock_words_and_the_same_grid(self):
        states = [dict(step=10,nz=1,T_c=10,time_s=1.e14,time_lo_s=.001)]
        row = dict(step=10,run="trial",shell=1,T=10,r_cm=1.,time_s=1.e14,time_lo_s=.001)
        grid = {0:0.}
        def read(data):
            return profiles(iter(data),"trial",states,{0},grid)
        self.assertEqual(read([row])[0][0]["T"],10.)
        for data in ([],[dict(row,time_lo_s=.002)],[dict(row,r_cm=2.)],[dict(row,step=11)]):
            with self.assertRaises(ValueError):
                read(data)


if __name__=="__main__":
    unittest.main()
