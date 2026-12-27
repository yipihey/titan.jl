"""Audit a logged TR-BDF2 peak and compare equal-clock refinements."""
import csv
from math import log, log1p, sqrt
from pathlib import Path
import sys

from compare_cloud_states import read
from compare_line_profiles import write_table
from refinement_cost import cost


def split(row):
    """Signed contributions from a linear path and the actual TR departure."""
    if row["family"] not in ("T","rho","x","E"):
        raise ValueError("Expected a logarithmic control variable")
    g = 2-sqrt(2)
    a,b,c = (float(row[key])+float(row["scale"]) for key in ("before","mid","after"))
    chord = a+g*(c-a)
    factor = float(row["weight"])/(3*g*float(row["rtol"]))
    linear = factor*((1-g)*log(a)+g*log(c)-log(chord))
    departure = factor*log1p((chord-b)/b)
    return dict(linear=linear,departure=departure,signed=linear+departure)


def compare(root,out):
    trials = list(cost(root,out))
    step = trials[0]["step"]
    with (root/"step_errors.csv").open() as stream:
        peak, = (r for r in csv.DictReader(stream) if int(r["step"])==step and r["accepted"]=="true")
    if peak["family"]!="x" or peak["component"]!="2":
        raise ValueError("Expected molecular fraction to control step")
    k = int(peak["k"])-1
    previous = None
    for trial in trials:
        n = trial["bins"]
        cfg,clock,s = read(out/f"bins-{n}.h5",precise=True)
        if previous is not None:
            if (cfg,clock,s["r"]) != (config,target,previous["r"]):
                raise ValueError("Different problem, clock or grid")
            for field in ("T","rho","x_chem_1","x_chem_2","x_chem_5","x_chem_6"):
                diff = [b-a for a,b in zip(previous[field],s[field],strict=True)]
                i = max(range(len(diff)),key=lambda j:abs(diff[j]))
                yield dict(step=step,bins=n,field=field,k=k+1,at_peak=s[field][k],
                           change=diff[k],worst_k=i+1,worst_change=diff[i])
        else:
            if s["x_chem_2"][k]!=float(peak["after"]):
                raise ValueError("Different accepted H2 fraction")
            config,target = cfg,clock
        previous = s


if __name__=="__main__":
    write_table(sys.stdout,list(compare(*map(Path,sys.argv[1:]))))
