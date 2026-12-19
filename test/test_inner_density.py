"""Test central density matching independently of the number of inner shells."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from check_inner_collapse import at_density
from check_inner_start import GRADED, first_unequal, shared_end, verify_inputs


class SharedStartup(unittest.TestCase):
    def test_controlled_inputs(self):
        with TemporaryDirectory() as tmp:
            roots=[Path(tmp)/k for k in ("a","b")]
            for i,r in enumerate(roots):
                r.mkdir()
                for name in ("config.toml","boundary.toml","Manifest.toml"):
                    (r/name).touch()
                mesh=["--nz","137","--core-cells","2","--bisect-log","35"] if i else [
                    "--nz","101","--core-cells","1"]
                files={k:str(i) for k in ("bin/titan","scripts/experiment.jl","src/experiments/ABN02.jl")}
                info=dict(git=GRADED[i],files=files,threads=1,patch_sha256=sha256(b"").hexdigest(),
                          args=["run","z19",*mesh])
                (r/"provenance.json").write_text(json.dumps(info))
            self.assertEqual(verify_inputs(*roots,graded=True),("101-shell","137-shell"))
            with self.assertRaisesRegex(ValueError,"revisions"):
                verify_inputs(*roots)
            for changes in (dict(threads=2),dict(args=info["args"]+["--cia"]),
                            dict(files=dict(files,other="x")),dict(args=info["args"][:-1]+["30"])):
                (roots[1]/"provenance.json").write_text(json.dumps(dict(info,**changes)))
                with self.assertRaises(ValueError):
                    verify_inputs(*roots,graded=True)

    def test_both_words(self):
        a=[dict(time_s=i,time_lo_s=0.) for i in range(5)]
        b=a[:3]+[dict(a[3],time_lo_s=1e-17)]
        self.assertEqual(first_unequal(a,b),3)
        with self.assertRaisesRegex(ValueError,"No unequal"):
            first_unequal(a,b[:3])
        with self.assertRaisesRegex(ValueError,"End both"):
            shared_end([(a,[]),(b,[])],True)
        data=[(a[:4],[]),(b,[])]
        self.assertEqual(shared_end(data,True),2)
        with self.assertRaisesRegex(ValueError,"shared 25"):
            shared_end(data,False)


def state(mass,temperature,fraction):
    centre = dict(mass_g=mass,temperature_mass_g_K=temperature*mass,
                  molecules=mass*fraction/2,hydrogen=mass,u_cm_s=-mass)
    # The full refined sphere and the original innermost shell are distinct.
    return [dict(centre,mass_g=10*mass),centre]


class CentralDensity(unittest.TestCase):
    def test_low_clock_and_extensive_weights(self):
        t = Fraction(10**16)
        when,w,profiles = at_density(state(1.,2.,1.),state(3.,6.,0.),t,t+1,2.)
        self.assertEqual((when-t,w),(Fraction(1,2),0.5))
        centre = profiles[1]
        self.assertEqual(centre["mass_g"],2.)
        self.assertEqual(centre["T_mass_K"],5.)
        self.assertEqual(centre["xH2"],0.25)
        self.assertEqual(centre["u_cm_s"],-2.)

    def test_require_bracket(self):
        a,b = state(2.,2.,1.),state(4.,4.,1.)
        self.assertEqual(at_density(a,b,1,2,4.)[1],1.)
        for args in ((a,b,1,2,1.),(a,b,1,2,5.),(a,b,2,1,3.),(b,a,1,2,3.)):
            with self.assertRaises(ValueError):
                at_density(*args)


if __name__=="__main__":
    unittest.main()
