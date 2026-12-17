"""Thermal-limit comparison of the two original HD fits and their revised join."""
import csv
import math
from pathlib import Path
import sys

from hd_partition import partitions, ratios


def check(path):
    table = partitions(path)
    join = 1862.606660650243
    for t in (1000.,1200.,1500.,1800.,1850.,join,1900.,1950.,2000.,2050.,2100.,2112.):
        binding,eos,thermal = ratios(table,t)
        x = math.log10(t)
        low = 10**math.fsum(c*x**i for i,c in enumerate(
            (-56.4737,5.88886,7.19692,2.25069,-2.16903,0.317887)))
        high = 3.17e-10*math.exp(-5207/t)
        reverse = 5.25e-11*math.exp(-4430/t+173900/t**2)
        before = low if t<=2000 else high
        after = low if t<=join else high
        yield dict(T_K=t,original=before,intersection=after,reverse=reverse,
                   original_ratio=before/reverse,intersection_ratio=after/reverse,
                   binding=binding,eos=eos,thermal=thermal,
                   original_over_thermal=before/reverse/thermal,
                   intersection_over_thermal=after/reverse/thermal)


if __name__ == "__main__":
    data = list(check(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
