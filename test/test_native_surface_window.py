"""Unit checks of target handling for rapid collapse on a large absolute clock."""
import unittest
from check_native_surface_window import bracket, clock_after, schedule
from check_radiation_trace import NG, budget, integrated_budget
from compare_cloud_states import shell_volume


class RadiationTest(unittest.TestCase):
    def test_stage_cancellation_and_group_index(self):
        state = dict(r=[0.,1.,2.],E=[1.]*(2*NG))
        pairs = [(0.,0.)]*(2*NG)
        pairs[0] = (1.,-2.)
        pairs[NG+1] = (-20.,20.)
        row = integrated_budget(state,pairs)
        self.assertEqual((row["signed_erg"],row["absolute_erg"]),(-1.,43.))
        self.assertEqual((row["shell"],row["group"],row["gross_erg"]),(2,2,40.))
        self.assertEqual(row["relative"],40./(NG*shell_volume(1.,2.)))
        stages = [([{"value":p[i]/h} for p in pairs],h,None,state)
                  for i,h in enumerate((2.,4.))]
        self.assertEqual(row,budget(stages,"value"))
        self.assertRaises(ValueError,integrated_budget,state,pairs[:-1])


class ClockTest(unittest.TestCase):
    def setUp(self):
        self.start=(2.**47,0.)
        self.dt=2.**-8
        self.stop=clock_after(self.start,self.dt)
        self.anchors={191:(self.start,self.stop,self.dt)}
        self.steps=[]
        for j,(duration,bin_id) in enumerate(((1,1),(1,1),(2,2)),191):
            hi,lo=clock_after(self.start,(1,2,4)[j-191]*self.dt/4)
            self.steps.append(dict(step=j,ref=191,bin=bin_id,time_s=hi,time_lo_s=lo,
                                   dt_s=duration*self.dt/4,proposal=self.dt,cap=self.dt/(4 if j==192 else 2)))

    def check(self):
        return list(schedule(iter(self.steps),190,2,self.anchors))

    def test_subdivision_below_clock_spacing(self):
        self.assertEqual(self.start[0],self.stop[0])
        self.assertEqual([match for _,_,match in self.check()],[False,False,True])
        samples=[dict(s,edge=i) for i,s in enumerate(self.steps)]
        self.assertEqual(bracket(samples,self.start),(self.dt/4,self.dt/2))
        self.assertEqual(bracket(samples[:1],self.start),(self.dt/4,None))

    def test_invalid_replay(self):
        for key,bad in (("cap",0.),("cap",self.dt),("step",191),("bin",2),("time_lo_s",0.)):
            old=self.steps[1][key]
            self.steps[1][key]=bad
            self.assertRaises(ValueError,self.check)
            self.steps[1][key]=old
        self.steps.pop()
        self.assertRaises(ValueError,self.check)

    def test_single_final_target(self):
        steps=[dict(r,ref=193,bin=1) for r in self.steps]
        def run():
            return list(schedule(iter(steps),190,1,{193:self.anchors[191]},
                                 control=False,final_only=True))
        self.assertEqual([end for _,_,end in run()],[False,False,True])
        steps[1]["cap"]=self.dt
        self.assertRaises(ValueError,run)
        steps[1]["proposal"]=self.dt/4
        self.assertTrue(run()[-1][-1])


if __name__=="__main__":
    unittest.main()
