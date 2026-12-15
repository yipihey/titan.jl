"""Forecast choices may change the next iterate, never the closure conditions."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_line_work import forecast_stage, check_projection


class ForecastTest(unittest.TestCase):
    settings=dict(newton_max_iter=6,h2_coupling_tol=1e-6)

    def row(self,i,d,*,forecast=math.inf,defer=False,accepted=False,pred=False,count=0):
        return {k:str(v).lower() for k,v in dict(dt=1.,theta=.5,iteration=i,relative=d,thermal=0.,
                 ratio=0.,node=1,limit=1e-6,eligible=math.isfinite(forecast),
                 estimate=forecast,defer=defer,accepted=accepted,predicted=pred,
                 predictions=count,niters=1,newton=i,gmres=2*i).items()}

    def test_predictor_requires_fresh_solve(self):
        rows=[self.row(1,.1),self.row(2,.01,forecast=.01*(.01/.1)),
              self.row(3,1e-8,pred=True,count=1),self.row(4,1e-9,count=1,accepted=True)]
        self.assertEqual(forecast_stage(rows,self.settings,True),(0,0))
        with self.assertRaises(ValueError):
            forecast_stage(rows[:2]+[dict(rows[2],accepted="true")],self.settings,True)

    def test_deferral_and_miss(self):
        rows=[self.row(1,.1),self.row(2,1e-5,forecast=1e-5*(1e-5/.1),defer=True)]
        self.assertEqual(forecast_stage(rows+[self.row(3,1e-6,accepted=True)],self.settings,True),(1,1))
        miss=self.row(3,9e-6,forecast=9e-6*(9e-6/1e-5))
        self.assertEqual(forecast_stage(rows+[miss,self.row(4,1e-6,accepted=True)],self.settings,True),(1,0))
        with self.assertRaises(ValueError):
            forecast_stage(rows+[dict(miss,predicted="true",predictions="1")],self.settings,True)
        with self.assertRaises(ValueError):
            forecast_stage(rows,self.settings,False)
        self.assertEqual(forecast_stage(rows,self.settings,True,discarded=True),(1,0))
        with self.assertRaises(ValueError):
            forecast_stage([rows[0],dict(rows[1],dt="2")],self.settings,True,discarded=True)

    def test_both_defects_count(self):
        rows=[self.row(1,.1),self.row(2,1e-7,forecast=.01*(.01/.1)),self.row(3,0.,accepted=True)]
        rows[1]["thermal"]="0.01"
        self.assertEqual(forecast_stage(rows,self.settings,True),(0,0))
        for k,v in (("estimate","0."),("node","0"),("ratio","nan"),("newton","12"),
                    ("eligible","false"),("thermal","-1")):
            with self.subTest(k=k),self.assertRaises(ValueError):
                forecast_stage([rows[0],rows[1]|{k:v},rows[2]],self.settings,True)

    def test_budget_reserves_fresh_solve(self):
        rows=[self.row(1,.01),self.row(2,.002),self.row(3,0.,accepted=True)]
        cfg=dict(self.settings,newton_max_iter=3)
        self.assertEqual(forecast_stage(rows,cfg,True),(0,0))
        with self.assertRaises(ValueError):
            forecast_stage(rows[:2]+[dict(rows[2],predicted="true",predictions="1")],cfg,True)

    def test_two_directions(self):
        # Successive differences span x and y, leaving only z.
        history=[[0.,0.,3.],[0.,2.,3.]]
        row=dict(vector=[1.,2.,3.],thermal="3",thermal_zone="3",eligible="true",
                 a="-1",b="-1",depth="2",projected="3")
        self.assertEqual(check_projection(row,history.copy(),True),2)
        with self.assertRaises(ValueError):
            check_projection(row,history.copy(),False)
        for key,value in (("a","1"),("b","0"),("projected","0"),("thermal_zone","2"),
                          ("vector",[1.,2.,float("nan")]),("eligible","false")):
            with self.subTest(key=key),self.assertRaises(ValueError):
                check_projection(row|{key:value},history.copy(),True)

    def test_must_use_logged_prediction(self):
        rows=[self.row(1,2.),self.row(2,1.,forecast=.5),self.row(3,0.,pred=True,count=1),
              self.row(4,0.,count=1,accepted=True)]
        for i,row in enumerate(rows):
            d=float(row["relative"])
            row.update(thermal=str(d),thermal_zone="1",vector=[d],
                       a=str(int(i==1)),b="0",depth=str(int(i==1)),projected="2" if i==0 else "0")
        self.assertEqual(forecast_stage(rows,self.settings,True),(0,0))
        with self.assertRaises(ValueError):
            forecast_stage(rows[:2]+[dict(rows[2],predicted="false",accepted="true",predictions="0")],
                           self.settings,True)


if __name__=="__main__":
    unittest.main()
