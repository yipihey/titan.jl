"""Run from the analysis repository with PYTHONPATH=scripts."""
import math
from csv import DictReader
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


def trajectory(root, label, last):
    _, start, state = read(ck(root,FIRST),precise=True)
    costs, curve = [], []
    def add(step,clock,data,diag):
        assert state["r"]==data["r"]
        def luminosity(shell):
            return 4*math.pi*data["r"][shell]**2*data["F_2"][shell]/3.828e33
        row = dict(label=label,step=step,seconds=remaining(start,clock),Tc=data["T"][0],
                   M_surface=float(diag["M_surface"]),M_enclosed_shock=float(diag["M_enclosed_shock"]),
                   R_shock=float(diag["R_accretion_shock"]),T125=data["T"][124],
                   H2_125=data["x_chem_2"][124],Hp_125=data["x_chem_1"][124],
                   T126=data["T"][125],H2_126=data["x_chem_2"][125],
                   L125=luminosity(125),L126=luminosity(126),L170=luminosity(170),sha256=file_digest(ck(root,step)))
        assert all(math.isfinite(row[k]) for k in FIELDS)
        curve.append(row)
    add(FIRST,start,state,window(root/"diagnostics.csv",FIRST,FIRST)[FIRST])
    previous=start
    for step,clock,data,diag,s in check(root,FIRST+1,last):
        dt = remaining(previous,clock)
        assert dt>0 and math.isclose(dt,float(s["dt_s"]),rel_tol=1e-14)
        add(step,clock,data,diag)
        costs.append(dict(label=label,**s))
        previous=clock
    if previous!=TARGET:
        raise ValueError(f"{label} has not landed on the requested clock")
    energy=list(window(root/"conservation.csv",FIRST+1,last).values())
    def total(field):
        return sum(int(s[field]) for s in costs)
    elapsed = remaining(start,TARGET)
    wall=math.fsum(float(s["wall_s"]) for s in costs)
    escaped=math.fsum(float(s["h2_escaped_erg"]) for s in energy)
    held=math.fsum(float(s["h2_held_erg"]) for s in energy)
    work=dict(label=label,last=last,steps=len(costs),physical_s=elapsed,tff_fraction=elapsed/35983529874075.22,
              solver_s=wall,sim_per_wall=elapsed/wall,newton=total("newton"),gmres=total("gmres"),
              transfers=total("h2_transfers"),rejN=total("rejected_newton"),rejE=total("rejected_error"),
              h2_escaped_erg=escaped,h2_held_erg=held,max_rel_imbalance=max(abs(float(r["rel_imbalance"])) for r in energy))
    return curve,costs,work


def end(root):
    with (root/"solver.csv").open() as f:
        for row in DictReader(f):
            if (float(row["time_s"]),float(row["time_lo_s"]))==TARGET:
                return int(row["step"])
    raise ValueError("Missing target")


def audit(ref,only,hold,out):
    assert file_digest(ck(ref,FIRST))=="c0832f7fcf55b3fe5d49d483751dfeeb718e06f96f95638f275f12f9dd221286"
    paths, costs, work, errors, endpoint, crossings = {}, [], [], [], [], []
    for label,root in (("reference",ref),("screen",only),("hold",hold)):
        if root!=ref:
            identical(ck(ref,FIRST),ck(root,FIRST))
        curve,steps,stats = trajectory(root,label,end(root))
        paths[label]=curve
        costs.extend(steps)
        work.append(stats)
        for a,b in zip(curve,curve[1:]):
            if a["R_shock"]!=b["R_shock"]:
                crossings.append(dict(label=label,step=b["step"],start_s=a["seconds"],end_s=b["seconds"],
                                      from_Rsun=a["R_shock"],to_Rsun=b["R_shock"]))
    for left,right,i,j in (("reference","screen",ref,only),("reference","hold",ref,hold),
                           ("screen","hold",only,hold)):
        x,y=paths[left],paths[right]
        for r in summarize(x,y,FIELDS):
            key=r["field"]
            rel=(y[-1][key]-x[-1][key])/x[-1][key] if x[-1][key] else ""
            errors.append(dict(base=left,trial=right,**r,end_relative=rel))
        for r in compare(ck(i,end(i)),ck(j,end(j)),h2_opaque_core=i==ref):
            endpoint.append(dict(base=left,trial=right,**r))
    write(out/"curves.csv",[r for curve in paths.values() for r in curve])
    for name,data in (("solver",costs),("work",work),("errors",errors),
                      ("endpoint",endpoint),("crossings",crossings)):
        write(out/(name+".csv"),data)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
