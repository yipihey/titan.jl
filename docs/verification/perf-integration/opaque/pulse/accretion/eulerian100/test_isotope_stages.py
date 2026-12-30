import unittest

from isotope_stages import B, GAMMA, MSUN, report


def stage(step,tag,defect,residual):
    return [dict(step=step,stage=tag,k=k,h_s=2. if tag=="tr" else 1.,mass_g=MSUN,
                 defect=defect if k==1 else 0.,balance=residual if k==1 else 0.,
                 Rd=residual/2 if k==1 else 0.,old_d=-1e-8 if k==1 and tag=="bdf" else 1e-6,
                 d=1e-10) for k in range(1,101)]


class StageBudget(unittest.TestCase):
    def test_conserved_history(self):
        expected = 2e-7*(1+B)+3e-8
        data = (stage(1301,"tr",0.,0.)+stage(1301,"bdf",0.,0.)+
                stage(1302,"tr",2e-7,2e-7)+stage(1302,"bdf",expected,3e-8))
        a,b,c,d = report(data)
        self.assertIsNone(b["step_change"])
        self.assertEqual(c["D_residual"],2e-7)
        self.assertEqual(d["negative"],1)
        self.assertAlmostEqual(d["step_source"]/d["step_change"],1.,places=14)

    def test_reject_partial_history(self):
        a = stage(1301,"tr",0.,0.)
        b = stage(1301,"bdf",0.,0.)
        for data in ([],a,b,b+a,a[1:]+b,a+b+a+b):
            with self.assertRaises(ValueError):
                list(report(data))


class Decay(unittest.TestCase):
    def test_stability(self):
        from deuterium_clock import decay
        import math
        self.assertEqual(decay(0.), (1.,1.))
        self.assertAlmostEqual(decay(1+math.sqrt(2))[1],0.)
        self.assertAlmostEqual(decay(2/GAMMA)[0],0.)
        for z in (.1,1.,3.,1e6):
            mid,end = decay(z)
            self.assertAlmostEqual(mid-1,-GAMMA*z*(1+mid)/2,places=9)
            self.assertAlmostEqual(end*(1+GAMMA*z/2),(1+B)*mid-B)
        with self.assertRaises(ValueError):
            decay(-1.)


class ReplayRecord(unittest.TestCase):
    def test_clock_and_replay(self):
        import math
        from pathlib import Path
        from compare import rows
        root = Path(__file__).parent
        clock = list(rows(root/"isotope_clock.csv"))
        self.assertEqual([int(r["step"]) for r in clock],list(range(1300,1326)))
        for a,b in zip(clock,clock[1:]):
            self.assertEqual(math.fsum((float(a["t_s"]),float(a["time_lo_s"]),
                                       float(b["dt_s"]),-float(b["t_s"]),-float(b["time_lo_s"]))),0.)
        stages = list(rows(root/"extended_stages.csv"))
        self.assertEqual(len(stages),64)
        for i,r in enumerate(stages):
            self.assertEqual((int(r["step"]),r["stage"]),(1301+i//2,("tr","bdf")[i%2]))
        # Compare elapsed time allowing for the printed 10-digit durations.
        duration = math.fsum(float(r["h"])/GAMMA for r in stages[::2])
        archive = math.fsum(float(r["dt_s"]) for r in clock[1:])-float(clock[-1]["time_lo_s"])
        self.assertTrue(math.isclose(duration,archive,rel_tol=5e-10))
        tr,bdf = stages[44:46]
        self.assertEqual([tr["peak"],bdf["peak"]],["26","26"])
        self.assertGreater(float(tr["old_d"]),0)
        self.assertLess(float(bdf["old_d"]),0)
        step_source = (1+B)*float(tr["residual_Msun"])+float(bdf["residual_Msun"])
        self.assertTrue(math.isclose(step_source,float(bdf["step_source"]),rel_tol=1e-9))


class DeuteriumResidual(unittest.TestCase):
    def test_depletion_and_signed_history(self):
        from deuterium_residual import relative, sweep
        data = stage(1301,"tr",0.,0.) + stage(1301,"bdf",0.,0.)
        data[25].update(old_d=3.9527928651136665e-8, d=2.805952220164949e-15,
                        Rd=2.9622770331057725e-8)
        data[125].update(old_d=-8.15907649156473e-9, d=2.805952220164949e-15,
                         Rd=8.18396916664457e-9)
        self.assertAlmostEqual(relative(data[25],1e-8),0.7494136764033521)
        self.assertAlmostEqual(relative(data[125],1e-8),0.8183969166644569)
        for r in sweep(data):
            self.assertEqual((r["flagged"],r["tr"],r["negative"],r["negative_flagged"]),(2,1,2,1))
        data[25].update(old_d=0.,d=0.,Rd=-1e-14)
        self.assertAlmostEqual(relative(data[25],1e-8),1e-6)
        with self.assertRaises(ValueError):
            list(sweep(data[:-1]))
