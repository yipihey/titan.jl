import sys
import tempfile
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_accretion_window import intervals
from check_surface_history import flow_history, R_SUN


class AccretionTest(unittest.TestCase):
    def test_larger_radius_on_both_moves(self):
        grid=[0.,R_SUN,2*R_SUN]
        # The diagnostic moves out, stays there and moves back in.
        masses=[[0.,3.,5.],[0.,4.,7.],[0.,5.,9.],[0.,6.,11.]]
        rows=[dict(j_surface=j+1,R_surface=float(j),M_surface=masses[i][j],
                   time_s=float(i),time_lo_s=0.,dt_s=1.)
              for i,j in enumerate((1,2,2,1))]
        table=flow_history(rows,masses,grid,0,3)
        self.assertEqual([r["through_face"] for r in table],[2,2,2])
        self.assertEqual([r["flow_solar"] for r in table],[2.,2.,2.])
        self.assertEqual([r["selection_solar"] for r in table],[2.,0.,-5.])
        self.assertEqual(table[-1]["surface_growth"],3.)
        rows[2]["R_surface"]=1.
        with self.assertRaises(AssertionError):
            flow_history(rows,masses,grid,0,3)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.surface = self.root/"surface.csv"
        self.faces = self.root/"faces.csv"
        self.surface.write_text("step,dt_s,core,edge,M_hydrostatic,M_surface\n"
                                "3,100,1,2,1,4\n4,1,2,2,6,6\n5,3,1,2,3,9\n")
        self.faces.write_text("step,face,radius_cm,mass_sun\n"
                              "3,1,10,1\n3,2,20,4\n4,1,10,2\n4,2,20,6\n5,1,10,3\n5,2,20,9\n")

    def test_selection(self):
        a,b = intervals(self.root,[3,5])
        self.assertEqual(a["duration_s"],4)
        self.assertEqual(a["face_changes"],2)
        self.assertEqual(a["previous_radius_gain_sun"],4)
        self.assertEqual(a["selection_sun"],-2)
        self.assertEqual(a["absolute_selection_sun"],10)
        self.assertEqual(a["fixed_final_radius_gain_sun"],2)
        self.assertEqual(b["selection_sun"],0)
        self.assertEqual(b["previous_radius_gain_sun"],5)
        self.assertEqual(b["apparent_mean_sun_yr"],5*31557600/4)
        for row in intervals(self.root,[3,4,5]):
            self.assertEqual(row["previous_radius_gain_sun"]+row["selection_sun"],row["change_sun"])

    def test_inconsistent(self):
        with self.assertRaises(ValueError):
            list(intervals(self.root,[3,3]))
        for path,a,b in [(self.surface,"4,1,2,2","4,1,0,2"),(self.surface,"5,3,1,2,3","5,3,1,2,4"),
                         (self.faces,"4,1,10,2","4,1,11,2"),(self.faces,"5,2,20,9","5,2,20,9\n5,2,20,9")]:
            original = path.read_text()
            path.write_text(original.replace(a,b))
            with self.assertRaises(ValueError):
                list(intervals(self.root,[3,5]))
            path.write_text(original)
