"""Analytic checks for the shock chemistry audit."""
import unittest

from check_front_response import adjacent, solve, stage, verify, summarize
from check_h2_turnover import B, GAMMA, C2


class FrontResponse(unittest.TestCase):
    def test_pivot_and_scaling(self):
        J = [[0.,2.],[1.,4.]]
        sample = [dict(h=2.,mass=4.,x=.25,base=1.,relative=1.),
                  dict(h=2.,mass=2.,x=.125,base=.375,relative=-1.)]
        self.assertEqual(verify(J,sample),(0.,0.))
        sample[0]["relative"] = -1.
        with self.assertRaises(ValueError):
            verify(J,sample)
        with self.assertRaises(ValueError):
            solve([[1.,2.],[2.,4.]],[1.,2.])
        with self.assertRaises(ValueError):
            solve([[1.,2.]],[1.])

    def test_rounding_of_elimination(self):
        # Adding one to 2^54 in a binary64 elimination loses the pivot.
        self.assertEqual(solve([[1.,2.**54,1.],[1.,-1.,0.],[1.,0.,0.]],
                               [1.,0.,0.]),[0.,0.,1.])

    def test_elimination_mixes_large_and_small_rows(self):
        # In binary64 elimination the second RHS rounds to -0.5 and
        # back substitution gives zero for the small unknown.
        J = [[1.,1.],[.5,0.]]
        self.assertEqual(solve(J,[1.,1e-20],trial=[0.,1.]),[2e-20,1.])
        with self.assertRaises(ValueError):
            solve(J,[1.,1e-20],trial=[.5,1.])

    def test_adjacent_inputs_are_separate(self):
        state = {f"x_chem_{s}":[s/16] for s in range(1,7)}
        state["T"] = [2000.]
        c = dict(dt=.5,mass=2.,fraction=.125,residual=3.)
        data = [dict(n=1,i=1,k=1,theta=.5,j=j,v=j/16 if j else 2000.,
                     x=.125,h=.5,mass=2.,base=3.,minus=3.,plus=3.) for j in range(7)]
        data[0]["plus"] = 0.
        data[5]["minus"] = -2.
        data[2]["minus"] = 2.
        self.assertEqual(adjacent(iter(data),(1,1,.5,1),c,state),
                         dict(temperature=3.,chemical=5.,molecular=1.,
                              bracket_T=True,bracket=True,bracket_x=False))
        data[0]["v"] = 2.
        with self.assertRaises(ValueError):
            adjacent(iter(data),(1,1,.5,1),c,state)

    def test_weights_and_spacing(self):
        channels = {(1,1,t,1):dict(previous_mass=1.,mass=1.,dt=h,previous_fraction=.5,
                                    fraction=.5,inflow=0.,advection=.125,mixing=.25,
                                    chemistry=0.,residual=r)
                    for t,h,r in ((.5,GAMMA,1.),(1.,C2,-1.))}
        samples = [dict(n=1,i=1,k=1,theta=t,power=p,base=r,after=-2*r,
                        condition=1.,backward=0.,discrepancy=0.,max_species=0.,
                        relative=0.,dx=p,shift_ulps=0.,temperature=0.,molecular=0.,
                        chemical=0.,bracket=False,bracket_x=False,bracket_T=False)
                   for t,r in ((.5,1.),(1.,-1.)) for p in (16,17,18)]
        out = summarize(samples,channels,1,1)
        self.assertEqual(out["max_spread"],2.)
        self.assertAlmostEqual(out["abs_before"],1.)
        self.assertAlmostEqual(out["abs_after"],2.)
        self.assertAlmostEqual(out["required_source"],-.375)
        self.assertAlmostEqual(out["residual"],(1+B)*GAMMA-C2)
        self.assertEqual(out["worsened"],2)

    def test_stage_order_and_matrix_mismatch(self):
        state = {f"x_chem_{s}":[.125] for s in range(1,7)}
        state["T"] = [2000.]
        c = {1:dict(dt=.125,mass=1.,fraction=.125,residual=.25)}
        common = dict(n=1,i=1,k=1,theta=1.,x=.125,h=.125,mass=1.,base=.25)
        neighbours = [dict(**common,j=j,v=.125 if j else 2000.,minus=.25,plus=.25)
                      for j in range(7)]
        sample = [dict(**common,s=s,spacing=2.**-p,relative=-.25,condition=1.,
                       trial=.09375,after=0.) for p in (16,17,18) for s in range(1,7)]
        J = [[float(i==j) for j in range(6)] for i in range(6)]*3
        def run():
            return list(stage(iter(J),iter(sample),iter(neighbours),c,state,1,1,1.,[1]))
        self.assertEqual([r["dx"] for r in run()],[-.03125]*3)
        J[0][0] = 2.
        with self.assertRaises(ValueError):
            run()
        J[0][0] = 1.
        sample.reverse()
        with self.assertRaises(ValueError):
            run()
