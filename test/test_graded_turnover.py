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
        for r in rows("neutral.csv")+rows("pair.csv"):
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
        for nz,start,end,turn in ((101,383,411,385),(137,384,413,387),
                                  (101,437,466,448),(137,439,468,450)):
            recovery = start>=437
            window = [r for r in rows("recovery.csv" if recovery else "turnover.csv")
                      if int(r["nz"])==nz]
            self.assertEqual([int(r["step"]) for r in window],list(range(start,end+1)))
            extreme = min if recovery else max
            peak = int(extreme(window,key=lambda r:float(r["xH2"]))["step"])
            self.assertEqual(peak,449 if recovery and nz==137 else turn)
            for r in window:
                step = int(r["step"])
                p = pairs.pop((nz,step))
                self.assertEqual([int(s["k"]) for s in p],[1] if nz==101 else [1,2])
                net = fsum(float(s["net"]) for s in p)
                self.assertEqual(net<0,not recovery and step>=turn)
                self.assertEqual(float(r["net"])<0,step<turn if recovery else step>=turn)
                if recovery:
                    for k in ("line_erg_s","gas_loss_erg_s"):
                        self.assertEqual(float(r[k])<0,step>=(457 if nz==101 else 459))
                    self.assertEqual(float(r["min_L"])<0,float(r["line_erg_s"])<0)
                    self.assertLessEqual(float(r["min_L"]),float(r["line_erg_s"]))
                    self.assertGreater(float(r["escape"]),float(r["peak_loss"]))
                    self.assertEqual(int(r["peak_shell"]),54 if nz==101 else 90)
                    self.assertEqual(float(r["peak_outer_cm"]),1427259953506894.8)
                    if step==end:
                        self.assertEqual(float(r["min_r_cm"]),4851390489500.203)
                gross = fsum(abs(float(s["net"])) for s in p)
                self.assertAlmostEqual(net,float(r["neutral"]),delta=2**-23*gross)
                self.assertAlmostEqual(fsum(float(r[k]) for k in CHANNELS),float(r["net"]),
                                       delta=2**-23*float(r["scale"]))
        self.assertFalse(pairs)

    def test_deuterium_cancellation(self):
        samples = {(r["nz"],r["step"]):r for r in rows("recovery.csv")}
        groups = defaultdict(list)
        for r in rows("exchange.csv"):
            groups[r["nz"],r["step"]].append(r)
            self.assertEqual(float(r["guard"]),1.)
            self.assertGreater(float(r["qex"])/float(r["q3"]),3.)
        self.assertEqual(len(groups),12)
        for key,p in groups.items():
            self.assertEqual([s["k"] for s in p],["1"] if key[0]=="101" else ["1","2"])
            def rate(k):
                return fsum(float(r["v"])*float(r[k]) for r in p)
            neutral,charged,three = map(rate,("nx","fr","hd3"))
            self.assertGreater(neutral,0)
            self.assertLess(three,0)
            self.assertAlmostEqual(-neutral-charged,float(samples[key]["hd"]),
                                   delta=2**-23*(abs(neutral)+abs(charged)))
            self.assertLess(abs(three+neutral+charged)/neutral,9e-6)


if __name__=="__main__":
    unittest.main()
