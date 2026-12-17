from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from check_hot_transfer import profile_counts


class TransferSamples(unittest.TestCase):
    def setUp(self):
        self.folder=TemporaryDirectory()
        self.addCleanup(self.folder.cleanup)
        self.log=Path(self.folder.name)/"flat.txt"
        self.sample="""  100 0 @Titan/scripts/profile_cloud_steps.jl 12 profile_step!
  58 0 @Titan/src/kinetics/H2Lines.jl 179 solve_h2_ali!
  21 0 @Titan/src/kinetics/H2Formal.jl 152 _leg!
  36 0 @Titan/src/kinetics/H2Formal.jl 154 _leg!
  21 0 @Titan/src/kinetics/H2Lines.jl 295 solve_h2_ali!(ws::Workspace, ...)
  39 0 @Titan/src/solver/NewtonKrylov.jl 314 newton_solve!
  23 0 @Titan/src/solver/NewtonKrylov.jl 137 jv_ad!
  12 0 @Titan/src/hydro/ZoneResponse.jl 555 _zone_conv_thermo_lresp
"""

    def test_entry_counts(self):
        self.log.write_text(self.sample)
        stats=profile_counts(self.log)
        self.assertEqual((stats["line"],stats["diagnostic"],stats["population"]),(58,21,36))
        self.assertEqual(stats["solver"],100)

    def test_mixed_or_incomplete_samples(self):
        for bad in (self.sample+self.sample,self.sample.replace("  21 0","  23 0"),
                    self.sample.replace("154 _leg!","154 unrelated")):
            self.log.write_text(bad)
            with self.assertRaises((ValueError,KeyError)):
                profile_counts(self.log)


if __name__=="__main__":
    unittest.main()
