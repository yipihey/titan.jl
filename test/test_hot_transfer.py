from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from check_hot_transfer import profile_counts, timed_work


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

    def test_timing_excludes_compilation(self):
        rows=[dict(step=str(k),warmup="false",compile_s="0",dt_s="8",wall_s="2",gc_s=".1",
                   newton="3",gmres="5",transfers="2",reuses="1",allocated_bytes="10",
                   peak_rss_bytes=str(k)) for k in range(650,653)]
        work=timed_work(rows)
        self.assertEqual((work["wall_s"],work["allocated_bytes"],work["peak_rss_bytes"]),(6,30,652))
        for change in (dict(warmup="true"),dict(compile_s=".01"),dict(step="651")):
            with self.assertRaises(ValueError):
                timed_work([dict(rows[0],**change),*rows[1:]])

    def test_mixed_or_incomplete_samples(self):
        for bad in (self.sample+self.sample,self.sample.replace("  21 0","  23 0"),
                    self.sample.replace("154 _leg!","154 unrelated")):
            self.log.write_text(bad)
            with self.assertRaises((ValueError,KeyError)):
                profile_counts(self.log)


if __name__=="__main__":
    unittest.main()
