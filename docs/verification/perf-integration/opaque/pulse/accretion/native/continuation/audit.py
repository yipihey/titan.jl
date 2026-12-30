"""Run from the analysis repository with PYTHONPATH=scripts."""
import math
from csv import DictReader
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
sys.path.insert(0,"docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse")
from check import ck, identical, write
from check_cloud_export import check, window
from cloud_prefix import file_digest
from compare import summarize
from compare_cloud_states import compare, read
from refinement_cost import remaining

FIRST = 6046
TARGET = (136594603667000.,0.)
FIELDS = ("Tc","M_surface","M_enclosed_shock","T125","H2_125","Hp_125","T126","H2_126","L125","L126","L170")


PRECURSOR = (127,128,129,133)
EXTRA = tuple(f"{field}{k}" for k in PRECURSOR for field in ("T","H2_","IR","L"))


def trajectory(root, label, last, first=FIRST, target=TARGET, extended=False):
    _, start, state = read(ck(root,first),precise=True)
    costs, curve = [], []
    def add(step,clock,data,diag):
        assert state["r"]==data["r"]
        def luminosity(shell,group=2):
            return 4*math.pi*data["r"][shell]**2*data[f"F_{group}"][shell]/3.828e33
        row = dict(label=label,step=step,seconds=remaining(start,clock),Tc=data["T"][0],
                   M_surface=float(diag["M_surface"]),M_enclosed_shock=float(diag["M_enclosed_shock"]),
                   R_shock=float(diag["R_accretion_shock"]),T125=data["T"][124],
                   H2_125=data["x_chem_2"][124],Hp_125=data["x_chem_1"][124],
                   T126=data["T"][125],H2_126=data["x_chem_2"][125],
                   L125=luminosity(125),L126=luminosity(126),L170=luminosity(170),sha256=file_digest(ck(root,step)))
        if extended:
            for k in PRECURSOR:
                row[f"T{k}"]=data["T"][k-1]
                row[f"H2_{k}"]=data["x_chem_2"][k-1]
                row[f"IR{k}"]=luminosity(k,1)
                row[f"L{k}"]=luminosity(k)
        assert all(math.isfinite(row[k]) for k in (FIELDS+EXTRA if extended else FIELDS))
        curve.append(row)
    add(first,start,state,window(root/"diagnostics.csv",first,first)[first])
    previous=start
    for step,clock,data,diag,s in check(root,first+1,last):
        dt = remaining(previous,clock)
        assert dt>0 and math.isclose(dt,float(s["dt_s"]),rel_tol=1e-14)
        add(step,clock,data,diag)
        costs.append(dict(label=label,**s))
        previous=clock
    if previous!=target:
        raise ValueError(f"{label} has not landed on the requested clock")
    energy=list(window(root/"conservation.csv",first+1,last).values())
    def total(field):
        return sum(int(s[field]) for s in costs)
    elapsed = remaining(start,target)
    wall=math.fsum(float(s["wall_s"]) for s in costs)
    escaped=math.fsum(float(s["h2_escaped_erg"]) for s in energy)
    held=math.fsum(float(s["h2_held_erg"]) for s in energy)
    work=dict(label=label,last=last,steps=len(costs),physical_s=elapsed,tff_fraction=elapsed/35983529874075.22,
              solver_s=wall,sim_per_wall=elapsed/wall,newton=total("newton"),gmres=total("gmres"),
              transfers=total("h2_transfers"),rejN=total("rejected_newton"),rejE=total("rejected_error"),
              h2_escaped_erg=escaped,h2_held_erg=held,max_rel_imbalance=max(abs(float(r["rel_imbalance"])) for r in energy))
    return curve,costs,work


def end(root,target):
    with (root/"solver.csv").open() as f:
        for row in DictReader(f):
            if (float(row["time_s"]),float(row["time_lo_s"]))==target:
                return int(row["step"])
    raise ValueError("Missing target")


def audit(ref,only,hold,out,third=False):
    first,target = (FIRST,TARGET) if hold else (6118,(136594623667000.,0.))
    if third:
        if hold:
            raise ValueError("No hold experiment for third interval")
        first,target=6405,(136594663667000.,0.)
    runs = {"reference":ref, "screen":only}
    if hold:
        runs["hold"]=hold
    assert file_digest(ck(ref,FIRST))=="c0832f7fcf55b3fe5d49d483751dfeeb718e06f96f95638f275f12f9dd221286"
    paths, costs, work, errors, endpoint, crossings = {}, [], [], [], [], []
    if third:
        assert file_digest(ck(ref,first))=="8cce10399d020700f26ca14c39be94ccc14589865cd8463380887414a5097804"
        assert file_digest(ck(only,first))=="b9ab4b6202531cc2dc0e3658e5206694ae3c7a19dd7195b9b672f08d7b5f857d"
    elif not hold:
        assert file_digest(ck(ref,first))=="e4148a9db8d095096af12cc4aed62e1ba40cb3d9c578564f754f702f3ab328ba"
        assert file_digest(ck(only,first))=="76925ed5e191eda07ae4eb17298fd559b22d512deea118a6fd5008b23ee9dd3c"
    for label,root in runs.items():
        if root!=ref:
            identical(ck(ref,FIRST),ck(root,FIRST))
        curve,steps,stats = trajectory(root,label,end(root,target),first,target,third)
        paths[label]=curve
        costs.extend(steps)
        work.append(stats)
        for a,b in zip(curve,curve[1:]):
            if a["R_shock"]!=b["R_shock"]:
                crossings.append(dict(label=label,step=b["step"],start_s=a["seconds"],end_s=b["seconds"],
                                      from_Rsun=a["R_shock"],to_Rsun=b["R_shock"]))
    for (left,i),(right,j) in combinations(runs.items(),2):
        x,y=paths[left],paths[right]
        for r in summarize(x,y,FIELDS+EXTRA if third else FIELDS):
            key=r["field"]
            rel=(y[-1][key]-x[-1][key])/x[-1][key] if x[-1][key] else ""
            errors.append(dict(base=left,trial=right,**r,end_relative=rel))
        for r in compare(ck(i,end(i,target)),ck(j,end(j,target)),h2_opaque_core=i==ref):
            endpoint.append(dict(base=left,trial=right,**r))
    write(out/"curves.csv",[r for curve in paths.values() for r in curve])
    for name,data in (("solver",costs),("work",work),("errors",errors),
                      ("endpoint",endpoint),("crossings",crossings)):
        write(out/(name+".csv"),data)


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ref",type=Path)
    parser.add_argument("only",type=Path)
    parser.add_argument("hold",type=Path,nargs="?",help="Include hold for the first interval. Omit for the second.")
    parser.add_argument("out",type=Path)
    parser.add_argument("--third",action="store_true",help="Compare two shock crossings starting at step 6405.")
    audit(**vars(parser.parse_args()))
