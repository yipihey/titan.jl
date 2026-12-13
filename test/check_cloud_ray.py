"""Verify group sums, reconstruct the original harmonic mean and compare slopes."""
import csv
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as stream:
        for row in csv.DictReader(stream):
            values = {k:float(v) for k,v in row.items()}
            assert all(map(math.isfinite, values.values()))
            yield values


def check(path):
    bands = list(read(path/"groups.csv"))
    rows = list(read(path/"response.csv"))
    edge = list(read(path/"edge.csv"))
    assert edge and len(rows)==3*len(edge) and len(bands)==6*len(rows)
    assert [r["step"] for r in edge]==sorted({r["step"] for r in edge})
    print(path.name,len(edge),"endpoints")
    for i,r in enumerate(rows):
        groups = bands[6*i:6*(i+1)]
        e = edge[i//3]
        assert [g["group"] for g in groups]==list(range(1,7))
        assert all(g["step"]==r["step"]==e["step"] and g["h"]==r["h"] for g in groups)
        assert e["T_K"]==r["T_K"] and e["group"]==4 and e["tau"]==groups[3]["tau"]
        assert r["h"]==2.**(-12-i%3)
        a = e["weight_lo"]
        inv = a/e["tau_lo"]+(1-a)/e["tau_hi"]
        # One rounded weight and its complement, two divisions, a sum
        # and a reciprocal. Use the measured recombination gap as well.
        tol = 8*math.ulp(1.)+abs(e["relative_gap"])
        assert math.isclose(1/inv,e["tau"],rel_tol=tol)
        assert math.isclose((a/e["tau_lo"])/inv,e["inverse_lo"],rel_tol=tol)
        for part,total in (("outgoing","origin"),("evolved","evolved"),("formal","formal"),
                           ("continuum","continuum"),("extra_line","line")):
            terms = [g[part] for g in groups]
            # Six-term Float64 summation including signed cancellation.
            assert abs(math.fsum(terms)-r[total])<=6*math.ulp(math.fsum(map(abs,terms)))
    print("max relative opacity gap",max(abs(e["relative_gap"]) for e in edge))
    for key in ("formal","continuum","line","pressure_ratio"):
        for j in (1,2):
            changes = []
            for x,y in zip(rows[j-1::3],rows[j::3]):
                a,b = x[key],y[key]
                changes.append((abs(a-b)/max(abs(a),abs(b)) if a or b else 0,int(x["step"])))
            print(key,"halving",j,"max fractional change and step",max(changes))


if __name__=="__main__":
    for root in sys.argv[1:]:
        check(Path(root))
