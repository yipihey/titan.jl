"""Run with python3 -B test/test_line_profiles.py."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from compare_cloud_forces import Snapshot, matched
from compare_cloud_states import outer_fields
from compare_line_profiles import report, endpoint, L_SUN, shell_volume, nested_rows


class LineProfiles(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.diag = self.root/"diagnostics.csv"
        self.header = "step,time_s,dt_s,h2_escape\n"
        self.diag.write_text(self.header+"1,10,10,0\n")
        (self.root/"boundary.toml").write_text("")
        # Equal source and sink cancel completely at the surface.
        self.frame = dict(h2_div=[1/shell_volume(0,1),-1/shell_volume(1,2)],
                          h2_L=[1/L_SUN,0],h2_line_net=[2,-1])
        self.snap = Snapshot(dict(convection=dict(alpha_t=1.)),dict(r=[0.,1.,2.]),
                             10.,self.frame,[1.,2.],dict(r=[0.,1.,2.]))

    def read(self, **kwargs):
        fields = dict(channel_error=0.,rho=1.,T_K=100.,xH2=.1,
                      neutral=1.,hm=2.,net=3.,dt_over_chem=.1)
        with (patch("compare_line_profiles.measure",return_value=fields),
              patch("compare_line_profiles.checkpoint_clock",return_value=(1,10.,10.))):
            return list(endpoint(self.root,1,self.snap,**kwargs))

    def test_slice_clock(self):
        pin = self.root/"pin"
        pin.mkdir()
        for tail in (0,1e-17):
            (pin/"diagnostics.csv").write_text("step,time_s,dt_s,h2_escape,time_lo_s\n1,10,10,0,"+str(tail)+"\n")
            if tail:
                with self.assertRaisesRegex(ValueError,"pinned diagnostic clock"):
                    self.read(pinned=True)
            else:
                self.assertEqual(self.read(pinned=True),self.read())

    def test_emission_and_absorption(self):
        first,last = self.read()
        self.assertAlmostEqual(first["line_erg_s"],1.)
        self.assertAlmostEqual(last["line_erg_s"],-1.)
        self.assertEqual(first["gas_loss_erg_s"],2*shell_volume(0,1))
        self.frame["h2_L"][0] *= 2
        with self.assertRaisesRegex(ValueError,"shell 1"):
            self.read()

    def test_clock_and_surface(self):
        for row in ("2,10,10,0","1,10,9,0","1,11,10,0","1,10,0,0","1,10,10,2","1,10,10,nan"):
            self.diag.write_text(self.header+row+"\n")
            with self.subTest(row=row), self.assertRaises(ValueError):
                self.read()

    def test_comparison_preserves_runs(self):
        other = self.root/"other"
        target = self.root/"results"
        for runs in ((self.root,other),(other,self.root)):
            with self.assertRaisesRegex(ValueError,"outside both runs"):
                report(target,runs[0],1,runs[1],1)
        self.assertFalse(target.exists())

    def test_initial_state_and_time(self):
        other = self.snap._replace(config=dict(convection=dict(alpha_t=.01)))
        for bad in (other._replace(time=10.1),other._replace(time_lo=2**-60),other._replace(initial=dict(r=[0.,1.5,2.])),self.snap):
            with patch("compare_cloud_forces.snapshot",side_effect=[self.snap,bad]):
                with self.assertRaises(ValueError):
                    matched(self.root,1,self.root,1,vary_diffusion=True)

    def test_core_subdivision(self):
        fine = self.snap._replace(mass=[1.,3.,2.],state=dict(r=[0.,.5,1.,2.]))
        def cell(m,t,h,x,p,rate):
            return dict(mass_g=m,temperature_mass_g_K=m*t,hydrogen=h,molecules=h*x/2,
                        line_erg_s=p,net_molecules_s=rate)
        outer = cell(2.,200.,4.,.5,-1.,2.)
        coarse = [cell(4.,250.,4.,.5,1.,0.),outer]
        inner = [cell(1.,100.,3.,1.,3.,5.),cell(3.,300.,1.,0.,-2.,-6.)]
        with patch("compare_line_profiles.endpoint",side_effect=[coarse,[*inner,outer]]):
            a,b = nested_rows((self.snap,fine,[0,2,3]),None,2,None,3)
        self.assertEqual((a["trial_first"],a["trial_last"],b["trial_first"]),(1,2,3))
        self.assertEqual(a["trial_xH2"],.75)
        self.assertEqual(a["trial_T_mass_K"],250.)
        self.assertEqual(a["trial_net_molecules_s"],-1.)
        self.assertEqual(a["delta_erg_s"],0.)
        self.assertEqual(b["trial_line_erg_s"],-1.)
        for bad in (fine._replace(config={}),self.snap):
            with self.assertRaisesRegex(ValueError,"refined grid"):
                nested_rows((self.snap,bad,[0,2,3]),None,2,None,3)

    def test_split_core_face_and_volume_offsets(self):
        a = dict(r=[0.,1.,2.],F=[0,0,1,2,3,4],h2_pops=[1,2,3,4])
        b = dict(r=[0.,.5,1.,2.],F=[0,0,9,9,1,2,3,4],h2_pops=[6,7,8,9,3,4])
        self.assertEqual(list(outer_fields(a,b)),[
            ("r",[1.,2.],[1.,2.]),("F",[1,2,3,4],[1,2,3,4]),("h2_pops",[3,4],[3,4])])
        for bad in [dict(b,r=[0.,.5,1.1,2.]),dict(b,r=[0.,0.,1.,2.]),dict(b,F=b["F"][1:])]:
            with self.assertRaises(ValueError):
                list(outer_fields(a,bad))


if __name__=="__main__":
    unittest.main()
