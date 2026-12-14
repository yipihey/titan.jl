"""Independently check the neutral pair and the precision of the channel sum."""
import csv
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys


def check(folder, central):
    with (folder/"cycle.csv").open() as a, (folder/"rounding.csv").open() as b, central.open() as c, localcontext() as ctx:
        ctx.prec = 90
        out = csv.writer(sys.stdout,lineterminator="\n")
        out.writerow(("step","rounded_sum","net","ratio","original_error","direct_error","fused_error","net_corrected"))
        count = 0
        for row, audit, sample in zip(*map(csv.DictReader,(a,b,c)),strict=True):
            step = int(row["step"])
            assert step == int(audit["step"]) == int(sample["step"])
            h,x,m,k,net,pair = (Decimal.from_float(float(v)) for v in
                (row["nH"],row["nH2"],audit["m"],audit["logK"],row["h2_net"],row["h2_three"]))
            ref = m*(h*h-k.exp()*x)
            assert float(ref) == float(audit["reference"])
            assert float(pair-ref) == float(audit["original_error"])
            assert float(net-pair+ref) == float(audit["net_corrected"])
            assert float(net) == float(audit["h2_net"])
            channels = math.fsum(float(sample[k]) for k in ("hm","ion","neutral","electron","lw","hd"))
            saved = float(sample["net"])
            out.writerow((step,channels,saved,channels/saved if saved else "",
                          *(audit[k] for k in ("original_error","direct_error","fused_error","net_corrected"))))
            count += 1
        assert count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(*map(Path,sys.argv[1:]))
