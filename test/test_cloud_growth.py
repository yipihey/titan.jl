"""Small failure cases for call accounting independent of a full solver replay."""
import unittest

from check_cloud_growth import call_summary, GAMMA, C2


class Calls(unittest.TestCase):
    def setUp(self):
        self.attempts = [dict(step=117,dt=2.,emax=1.3),dict(step=117,dt=1.,emax=0.5)]
        self.solver = [dict(step=117,gmres=26)]
        self.stages = []
        self.calls = []
        for label in ("midpoint","endpoint"):
            self.stages.append(dict(step=117,stage=label,solves=2,newton=3,gmres=5,predictions=0))
        for dt,initial,extra in ((2.,4,3),(1.,2,0)):
            for label,weight in (("midpoint",GAMMA),("endpoint",C2)):
                for iteration in (1,2):
                    self.calls.append(dict(step=117,dt=weight*dt,stage=label,iteration=iteration,
                        predicted="false",converged="true",ncauchy=0,
                        niters=1 if iteration==2 else initial,gmres_stage=(3 if iteration==1 else 5)+extra))

    def test_retry(self):
        result = call_summary(self.calls,self.attempts,self.solver,self.stages)
        self.assertEqual(result,dict(calls=8,accepted_calls=4,total_newton=16,
                         max_newton=4,max_accepted_newton=2,cauchy=0))

    def test_incomplete_or_mismatched(self):
        def reject(calls):
            self.assertRaises(ValueError,call_summary,calls,self.attempts,self.solver,self.stages)
        reject(self.calls[1:])
        reject(self.calls[:-1])
        reject(self.calls+self.calls)
        for update in (dict(dt=1),dict(step=118),dict(gmres_stage=6),dict(predicted="true"),
                       dict(converged="false"),dict(niters=3),dict(stage="midpoint")):
            reject(self.calls[:-1]+[dict(self.calls[-1],**update)])
        self.solver[0]["gmres"]=10
        reject(self.calls)


if __name__=="__main__":
    unittest.main()
