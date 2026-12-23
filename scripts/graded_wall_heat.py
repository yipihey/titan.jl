"""Integrate fixed-volume signed powers from graded_wall_heat.jl using both clock parts."""
import csv
import argparse
from fractions import Fraction
from itertools import groupby, pairwise
import math
from pathlib import Path

from compare_line_profiles import write_table

TERMS = ("kinetic","compression","gravity_work","advection","convection","exchange",
         "line","viscous","turbulent","conduction")
FIELDS = (*TERMS,"recon","flux","remainder","total","positive_compression",
          "positive_kinetic","negative_kinetic","gross_power","absolute_remainder")


def history(stream):
    for expected,(step,group) in enumerate(groupby(csv.DictReader(stream),lambda r:int(r["step"])),1):
        rows = list(group)
        if step!=expected or [int(r["k"]) for r in rows]!=list(range(1,7)):
            raise ValueError("Incomplete cloud history")
        if len({(r["time"],r["time_lo"],r["sha"]) for r in rows})!=1:
            raise ValueError("Mixed snapshots")
        fields = []
        for row in rows:
            r = {k:float(v) for k,v in row.items() if k!="sha"}
            if not all(map(math.isfinite,r.values())) or min(r["mass"],r["rho"],r["T"])<=0:
                raise ValueError("Invalid sample")
            if r["kinetic"]!=r["recon"]+r["flux"]:
                raise ValueError("Kinetic split inconsistent")
            gross = math.fsum(abs(r[k]) for k in TERMS)
            if abs(math.fsum(r[k] for k in TERMS)+r["remainder"]-r["total"])>len(TERMS)*math.ulp(gross):
                raise ValueError("Gas decomposition inconsistent")
            fields.append(dict(r,positive_compression=max(0.,r["compression"]),
                               positive_kinetic=max(0.,r["kinetic"]),negative_kinetic=min(0.,r["kinetic"]),
                               gross_power=gross,absolute_remainder=abs(r["remainder"])))
        yield Fraction(r["time"])+Fraction(r["time_lo"]),fields


def integral(samples,count,stride):
    # Trapezoidal rule. Retain the final point even for uneven stride.
    subset = samples[:-1:stride]+samples[-1:]
    increments = {k:[] for k in FIELDS}
    for (ta,a),(tb,b) in pairwise(subset):
        if tb<=ta:
            raise ValueError("Non-increasing clock")
        for k in FIELDS:
            increments[k].append(0.5*float(tb-ta)*math.fsum(r[k] for rows in (a,b) for r in rows[:count]))
    return {k:math.fsum(v) for k,v in increments.items()}


def summarize(samples):
    for count in (1,4,6):
        for stride in (1,2):
            data = integral(samples,count,stride)
            yield dict(first=int(samples[0][1][0]["step"]),last=int(samples[-1][1][0]["step"]),
                       shells=count,stride=stride,**data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rates",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--steps",nargs="+",type=int,required=True)
    args = parser.parse_args()
    with args.rates.open() as stream:
        samples = list(history(stream))
    if len(samples)<3 or not all(1<=s<=len(samples) for s in args.steps):
        raise ValueError("Need at least three endpoints and published samples")
    args.out.mkdir()
    with (args.out/"integrals.csv").open("x") as stream:
        write_table(stream,list(summarize(samples)))
    with args.rates.open() as source,(args.out/"samples.csv").open("x") as stream:
        reader = csv.DictReader(source)
        write_table(stream,[r for r in reader if int(r["step"]) in args.steps])
