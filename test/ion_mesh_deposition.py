"""Locate cumulative viscous heating without interpolating across a shock."""
import csv
from itertools import groupby
from math import fsum
from pathlib import Path
import sys

from check_ion_clock import save
from check_ion_mesh import BAND,GRIDS,subdivisions


def distribution(bins):
    """Each nonnegative contribution lies somewhere in its native mass bin."""
    total=fsum(weight for lo,hi,weight in bins)
    assert all(0<=lo<hi and weight>=0 for lo,hi,weight in bins)
    stats=dict(total=total)
    for p in (10,50,90):
        lower=upper=None
        if total:
            for i,(lo,hi,_) in enumerate(bins,1):
                if fsum(r[2] for r in bins[:i])>=total*(p/100):
                    lower,upper=lo,hi
                    break
            assert lower is not None
        stats[f"m{p}_lo"]=lower
        stats[f"m{p}_hi"]=upper
    return stats


def measure(folder):
    with (folder/"summary.csv").open() as file:
        times={r["case"]:float(r["high"]) for r in csv.DictReader(file)}
    with (folder/"heating.csv").open() as file:
        for name,rows in groupby(csv.DictReader(file),key=lambda r:r["case"]):
            parts=1 if name=="base" else GRIDS[name][0]
            start=sum(subdivisions(k,parts,name=="g8") for k in range(1,BAND.start))
            stop=start+parts*len(BAND)
            lo=0.
            bins=[]
            for k,row in enumerate(rows,1):
                hi=float(row["mass"])
                assert int(row["k"])==k and hi>lo
                if start<k<=stop:
                    bins.append((lo,hi,(hi-lo)*float(row["viscosity"])))
                lo=hi
            assert len(bins)==parts*len(BAND)
            yield dict(case=name,time=times.pop(name),**distribution(bins))
    assert not times


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<3:
        raise SystemExit("Expected NEW_CSV REPORT...")
    save(Path(sys.argv[1]),[row for folder in sys.argv[2:] for row in measure(Path(folder))])
