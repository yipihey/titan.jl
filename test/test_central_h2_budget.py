import csv
import math
from pathlib import Path
import runpy
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from central_h2_budget import B, C2, GAMMA, balance, groups

join = runpy.run_path(str(ROOT/"scripts/explorer/serve.py"))["join_tracer"]


def row(label,h,m0,x0,m,x,adv,mix,*,defect=0.,saved=None):
    total = (m*x-m0*x0)/h
    return dict(step=3,time_s=20.,dt_s=2.,stage=label,stage_s=h,
                old_g=m0,old_x=x0,new_g=m,new_x=x if saved is None else saved,row_x=x,
                mass_in_g_s=(m-m0)/h,advection_g_s=adv,mixing_g_s=mix,
                chemistry_g_s=total-adv-mix-defect,mass_residual_g_s=0.,
                tracer_residual_g_s=defect)


def stages():
    mid = row("midpoint",2*GAMMA,2.,.5,3.,.25,1.,2.)
    ms = 3.+B
    end = row("endpoint",2*C2,ms,(.75+B*(.75-1.))/ms,4.,.125,2.,-1.,defect=.125)
    return [mid,end]


class CentralH2(unittest.TestCase):
    def test_transport_and_dilution(self):
        r = row("endpoint",2.,2.,.25,4.,.5,.5,.5)
        for mode in ("be","be_fallback"):
            a = balance([r],mode,20.,2.)
            self.assertEqual(a["delta_x"],.25)
            self.assertEqual(a["advection_x"],.125)
            self.assertEqual(a["mixing_x"],.25)
            self.assertEqual(a["chemistry_x"],-.125)
            self.assertEqual(a["closure_x"],0.)
        # Don't count a difference between the saved and re-normalized
        # fractions as a residual of the solved transport equation.
        saved = math.nextafter(.5,0)
        a = balance([dict(r,new_x=saved)],"be",20.,2.)
        self.assertEqual(a["normalization_x"],saved-.5)
        self.assertEqual(a["row_residual_x"],0.)
        self.assertEqual(a["accounting_gap_x"],0.)

    def test_stage_weights_and_residual(self):
        a = balance(stages(),"trbdf2",20.,2.)
        self.assertAlmostEqual(a["closure_x"],C2/16)
        self.assertAlmostEqual(a["row_residual_x"],C2/16)
        self.assertAlmostEqual(a["accounting_gap_x"],0.)
        self.assertAlmostEqual(a["mixing_x"],(3/math.sqrt(2)-1)/2)
        self.assertAlmostEqual(a["delta_x"],sum(a[name+"_x"] for name in
                                   ("advection","mixing","chemistry","closure")))

    def test_reject_mixed_and_corrupt_stages(self):
        a,b = stages()
        for records in ([b,a],[a],[b],[a,b,b]):
            with self.assertRaises(ValueError):
                balance(records,"trbdf2",20.,2.)
        for field in ("dt_s","time_s","old_g","old_x","mixing_g_s","mass_in_g_s",
                      "tracer_residual_g_s","stage_s","mass_residual_g_s","row_x"):
            with self.subTest(field=field),self.assertRaises(ValueError):
                balance([a,dict(b,**{field:b[field]+1.})],"trbdf2",20.,2.)

    def test_live_append(self):
        a,b = stages()
        def meta():
            return dict(scalars=["step","time_s","dt_s"],frames=[dict(s=[3,20.,2.])])
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"central_h2.csv"
            with path.open("w") as f:
                writer = csv.DictWriter(f,fieldnames=a)
                writer.writeheader()
                writer.writerow(a)
                writer.writerow(b)
            complete = path.read_text()
            path.write_text(complete[:-5])
            pending = meta()
            join(pending,path,{3:"trbdf2"})
            self.assertTrue(all(x is None for x in pending["frames"][0]["s"][3:]))
            path.write_text(complete)
            ready = meta()
            join(ready,path,{3:"trbdf2"})
            s = dict(zip(ready["scalars"],ready["frames"][0]["s"],strict=True))
            self.assertEqual(s["tracer_delta_x"],-.375)
            with self.assertRaises(ValueError):
                join(meta(),path,{3:"be"})
            with self.assertRaises(ValueError):
                join(meta(),path,{3:"trbdf2"},dict(rows=[]))
            path.write_text(complete+complete.splitlines()[-1].replace("3,20.","5,20.")+"\n")
            with self.assertRaises(ValueError):
                list(groups(path))
            path.write_text(complete.rsplit("\n",2)[0]+"\n"+
                            complete.splitlines()[-1].replace("3,20.","4,20.")+"\n")
            with self.assertRaisesRegex(ValueError,"Missing central"):
                join(meta(),path,{3:"trbdf2"})

    def test_sparse_replay(self):
        def meta():
            return dict(scalars=["step","time_s","dt_s"],
                        frames=[dict(s=[2.,18.,1.]),dict(s=[3.,20.,2.]),dict(s=[4.,21.,1.])])
        record = dict(step=3,time_s=20.,dt_s=2.,mode="trbdf2",
                      **balance(stages(),"trbdf2",20.,2.))
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"central_h2.csv"
            data = meta()
            replay = dict(rows=[record],sha256="a"*64)
            join(data,path,{3:"trbdf2"},replay)
            self.assertEqual(data["tracer_replay_id"],replay["sha256"])
            i = data["scalars"].index("tracer_delta_x")
            self.assertEqual([r["s"][i] for r in data["frames"]],[None,-.375,None])
            for mismatch in (dict(time_s=21.),dict(dt_s=1.),dict(mode="be"),dict(step=1)):
                with self.assertRaises(ValueError):
                    join(meta(),path,{3:"trbdf2"},dict(replay,rows=[record|mismatch]))


if __name__=="__main__":
    unittest.main()
