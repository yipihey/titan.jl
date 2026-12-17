"""Selection and cost attribution for a continuous cloud replay."""
import unittest
from check_krylov_window import cold_start, interval, selection


class AngularWork(unittest.TestCase):
    def test_interval(self):
        self.assertEqual(interval(589,597,594),(588,597,594))
        for args in ((0,7,4),(589,597,590),(589,597,597),(589,597,598)):
            with self.assertRaises(ValueError):
                interval(*args)

    def setUp(self):
        self.row=dict(step=18,dt_s=5.,proposal_s=6.,cap_s=5.,gmres=12)
        self.choice=dict(step=18,id=72,group=2,family="F2",fraction=.55)
        fresh=dict(step=18,id=72,k=5,column_reuse="false",row_reuse="false",
                   corrected="true",direct=1e-6,rtol=1e-5)
        self.calls=[fresh,dict(fresh,id=73,k=3,column_reuse="true"),
                    dict(fresh,id=74,k=4)]

    def test_switch_only_on_fresh_band(self):
        r=selection(self.row,self.choice,self.calls)
        self.assertEqual((r["gmres2"],r["gmres3"]),(4,8))
        self.assertEqual((r["builds2"],r["builds3"]),(1,1))
        self.assertTrue(r["capped"])
        self.calls[2]["row_reuse"]="true"
        r=selection(self.row,self.choice,self.calls)
        self.assertEqual((r["gmres2"],r["gmres3"]),(0,12))

    def test_keep_lw(self):
        r=selection(self.row,dict(self.choice,group=3,family="F1"),self.calls)
        self.assertEqual((r["gmres2"],r["gmres3"]),(0,12))

    def test_cache_rebuild(self):
        base=dict(self.row,transfers=5,reuses=1,newton=11,rejected_newton=0,rejected_error=0)
        clean=dict(base,accepted_newton=11,transfers=6,reuses=0)
        cold_start(clean,base,"newton")
        for key,value in (("transfers",5),("reuses",1),("gmres",10),("accepted_newton",12)):
            with self.assertRaises(ValueError):
                cold_start(dict(clean,**{key:value}),base,"newton")

    def test_bad_record(self):
        for key,value in (("group",3),("family","E2"),("id",73),("fraction",2)):
            with self.assertRaises(ValueError):
                selection(self.row,dict(self.choice,**{key:value}),self.calls)
        for key,value in (("step",19),("direct",1e-4),("row_reuse","true"),
                          ("corrected","false"),("column_reuse","unknown"),("k",4)):
            with self.assertRaises(ValueError):
                selection(self.row,self.choice,[dict(self.calls[0],**{key:value}),*self.calls[1:]])


if __name__=="__main__":
    unittest.main()
