import csv
from pathlib import Path
import unittest

from chemistry import ratios

HERE = Path(__file__).parent


def rows(name):
    with (HERE/name).open() as stream:
        return list(csv.DictReader(stream))


class HotGas(unittest.TestCase):
    def test_sources_and_transport(self):
        data = rows("transport.csv")
        self.assertEqual(len(data),56)
        for k,first,last in ((119,4784,4812),(120,4890,4916)):
            window = rows(f"chem{k}.csv")
            trace = [r for r in data if int(r["k"])==k]
            for step,a,b in zip(range(first,last+1),window,trace,strict=True):
                self.assertEqual(int(a["step"]),step)
                self.assertEqual(int(b["step"]),step)
                self.assertEqual(float(a["xH2"]),float(b["x"]))
                self.assertEqual(ratios(float(a["T_K"])),
                                 (float(a["three_body_ratio"]),float(a["exchange_ratio"])))
                # Net rate is saved with one Float32 mantissa.
                self.assertAlmostEqual(float(b["chem"])*float(a["nH_tot"])/2/float(a["net"]),
                                       1.,delta=2**-24)
                self.assertEqual(float(b["adv"])+float(b["mix"])+float(b["chem"]),float(b["total"]))
                self.assertLess(float(b["total"]),0)
                self.assertGreater(float(b["adv"]),0)

    def test_cold_fit_excluded(self):
        with self.assertRaises(ValueError):
            ratios(2112.)


if __name__=="__main__":
    unittest.main()
