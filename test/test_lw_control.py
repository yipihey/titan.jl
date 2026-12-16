"""Regression tests for separate midpoint and full-step error decisions."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_ir_restart import complete_attempts
from check_midpoint_groups import B, GAMMA, energies, save


class RadiationDecisions(unittest.TestCase):
    def test_no_intergroup_cancellation(self):
        # LW dominates. Removing it by subtraction loses both unit terms.
        cell=[dict(tr_dt=GAMMA,shell=1,group=g,cs=1.,volume=1.,mass=1.,
                   opacity=0.,energy=0.,residual=value)
              for g,value in enumerate((1.,1.e24,1.,-42.,0.),2)]
        r=energies(1.,cell)
        self.assertEqual(r["group"],3)
        self.assertEqual(r["without_lw"],2*GAMMA*(1+B))
        self.assertEqual(r["group_5"],0.)
        with self.assertRaises(AssertionError):
            energies(1.,cell[1:])

    def test_midpoint_before_full_step(self):
        def record(i,dt,erg,retry):
            return dict(step=1,attempt=i,dt_s=dt,tr_dt=GAMMA*dt,erg=erg,
                        acoustic=2.,fraction=erg/2,limit=.005,retry=retry)
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            save(d/"restart.csv",[dict(step=1,newton_rejections=0,error_rejections=1)])
            terms=[[dict(dt=4.,rtol=.005)]]
            with self.assertRaises(AssertionError):
                complete_attempts(d,1,terms)
            path=d/"midpoints.csv"
            first=record(1,8.,.02,"true")
            second=record(2,4.,.01,"false")  # equality passes
            save(path,[first,second])
            self.assertEqual(complete_attempts(d,1,terms),[2])
            for edits in (dict(fraction=.1),dict(retry="true"),dict(attempt=1),
                          dict(dt_s=3.,tr_dt=3*GAMMA),dict(limit=.05)):
                path.unlink()
                save(path,[first,{**second,**edits}])
                with self.assertRaises(AssertionError):
                    complete_attempts(d,1,terms)


if __name__=="__main__":
    unittest.main()
