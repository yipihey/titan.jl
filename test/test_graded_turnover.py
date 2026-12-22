import csv
from collections import defaultdict
from math import fsum, exp, log, ulp
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from cloud_chemistry import forward, CHANNELS


def rows(name):
    with (ROOT/"docs/verification/graded-start/turnover"/name).open() as f:
        return list(csv.DictReader(f))


class Turnover(unittest.TestCase):
    def test_pair(self):
        pairs = defaultdict(list)
        for r in rows("neutral.csv"):
            key = int(r["nz"]),int(r["step"])
            pairs[key].append(r)
            T,H,H2,He,V = (float(r[k]) for k in ("T","nH","nH2","nHe","v"))
            self.assertEqual(float(r["guard"]),1)
            terms = forward(T,H,H2,He)
            f = V*fsum(terms[k] for k in ("forward_H","forward_H2","forward_He"))
            l = float(r["lnK_H2"])
            b = f*exp(l)*H2/(H*H)
            # The solver forms exp(l+log(H2)). Bound a last-bit log error
            # and the rounded log sum before allowing product roundoff.
            tol = 16*ulp(f+b) + b*(ulp(log(H2))+ulp(l+log(H2)))
            self.assertAlmostEqual(f,float(r["forward"]),delta=tol)
            self.assertAlmostEqual(b,float(r["reverse"]),delta=tol)
            self.assertAlmostEqual(f-b,float(r["net"]),delta=tol)
            self.assertAlmostEqual(float(r["forward"])-float(r["reverse"]),
                                   float(r["net"]),delta=4*ulp(f+b))
        records = rows("turnover.csv")
        for nz,start,end,turn in ((101,383,411,385),(137,384,413,387)):
            window = [r for r in records if int(r["nz"])==nz]
            self.assertEqual([int(r["step"]) for r in window],list(range(start,end+1)))
            self.assertEqual(int(max(window,key=lambda r:float(r["xH2"]))["step"]),turn)
            for r in window:
                step = int(r["step"])
                p = pairs.pop((nz,step))
                self.assertEqual([int(s["k"]) for s in p],[1] if nz==101 else [1,2])
                net = fsum(float(s["net"]) for s in p)
                self.assertEqual(net<0,step>=turn)
                self.assertEqual(float(r["net"])<0,step>=turn)
                self.assertAlmostEqual(net,float(r["neutral"]),delta=2**-23*abs(net))
                self.assertAlmostEqual(fsum(float(r[k]) for k in CHANNELS),float(r["net"]),
                                       delta=2**-23*float(r["scale"]))
        self.assertFalse(pairs)


if __name__=="__main__":
    unittest.main()
