"""Aggregate atomic H balance trials with the same mass weights as the energy profiles."""
import csv
from math import fsum
from pathlib import Path
import sys

from graded_ledger import read
from compare_line_profiles import write_table


def matched(rows, pin):
    samples = [x for x in rows if x["nz"]==int(pin["nz"]) and
               x["target"]==float(pin["target"]) and x["band"]==int(pin["band"])]
    n = {137:2,209:4}[int(pin["nz"])]
    start = (int(pin["band"])-1)*n+1
    steps = (int(pin["left"]),int(pin["right"]))
    if [(x["step"],x["k"]) for x in samples]!=[(s,k) for s in steps for k in range(start,start+n)]:
        raise ValueError("Unexpected checkpoint bracket")
    w = float(pin["weight"])
    weights = [(1-w if x["step"]==steps[0] else w)*x["mass"] for x in samples]
    def mean(key):
        return fsum(m*x[key] for m,x in zip(weights,samples,strict=True))/fsum(weights)
    return {k:mean(k) for k in ("hp","balance","swapped_T","swapped_rho","both","T")}


def compare(data):
    rows = read(data/"atomic_balance.csv")
    with (data/"inner_heat.csv").open() as stream:
        pins = list(csv.DictReader(stream))
    for target in (1e22,1.4e22,2e22):
        for band in (1,9):
            pair = [x for x in pins if x["match"]=="central" and
                    float(x["target"])==target and int(x["band"])==band]
            if [x["nz"] for x in pair]!=["137","209"]:
                raise ValueError("Unexpected runs")
            a,b = (matched(rows,p) for p in pair)
            # Average both directions and both orders of exchanging T and rho.
            def effect(key,other):
                def change(x):
                    return ((x[key]-x["balance"])+(x["both"]-x[other]))/2
                return (change(a)-change(b))/2
            temp = effect("swapped_T","swapped_rho")
            density = effect("swapped_rho","swapped_T")
            delta = b["balance"]-a["balance"]
            yield dict(target=target,band=band,dT=b["T"]-a["T"],hp=b["hp"]-a["hp"],
                       balance=delta,temperature=temp,density=density,remaining=delta-temp-density)


if __name__=="__main__":
    write_table(sys.stdout,list(compare(Path(sys.argv[1]))))
