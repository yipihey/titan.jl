"""Reconstruct a first-try acceptance or a single retry from the stage samples."""
from math import log, sqrt, ulp
from pathlib import Path
import sys
import tomllib

from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records


def audit(root, path, expect="retry"):
    check(expect in ("accepted","retry"),"Expected accepted or retry")
    rejections = int(expect=="retry")
    pin = root/"pin"
    peaks = list(records(path))
    step, = {r["step"] for r in peaks}
    pair = (int(step)-1,int(step))
    pinned_provenance(root,pin/"prefix.sha256",pair)
    rtol = tomllib.loads((root/"config.toml").read_text())["solver"]["dterr_rtol"]
    solve, = (r for r in records(pin/"solver.csv") if r["step"]==step)
    checks = [r for r in records(pin/"radiation_midpoints.csv") if r["step"]==step]
    check(solve["rejected_error"]==str(rejections) and solve["rejected_newton"]=="0"
          and len(checks)==rejections+1
          and all(r["retry"]=="false" for r in checks),"Wrong retry")
    old,end = [read(checkpoint(root,k))[2] for k in pair]
    families = {"T","rho","u","w","x","y","E"} | {f"E{i}" for i in range(1,7)}
    check(len(peaks)==len(checks)*len(families),"Wrong number of error records")
    for i,stage in enumerate(checks):
        accepted = i==rejections
        block = {r["family"]:r for r in peaks if r["dt"]==stage["dt_s"]}
        peak = max(block.values(),key=lambda r: float(r["value"]))
        check(set(block)==families and all(float(r["rtol"])==rtol
              and float(r["limit"])==1.2 and r["emax"]==peak["value"] for r in block.values()),
              "Changed estimator controls or peak")
        check((float(peak["value"])<=1.2)==accepted,"Wrong accept/reject decision")
        # Regression fixtures for the Run 99 retries through step 1185.
        expected = {"1091":("x","6","3"), "1104":("w","13","0"),
                    "1136":("x","18","2"), "1185":("u","21","0")}
        if rejections and step in expected:
            check((peak["family"],peak["k"],peak["component"])==expected[step],
                  "Changed limiting term or location")
        if accepted:
            check(stage["dt_s"]==solve["dt_s"] and peak["value"]==solve["error_estimate"],
                  "Managed error mismatch")
        check_samples(block,rtol,old,end if accepted else None)


def check_samples(block,rtol,old,end,mid=None):
    gamma = 2-sqrt(2)
    for name,r in block.items():
        check(0<=float(r["value"])<=float(r["emax"]),"Invalid maximum")
        field = ("x_chem_"+r["component"] if name=="x" else
                 "Y_nuc_"+r["component"] if name=="y" else
                 "E_"+r["component"] if name.startswith("E") else name)
        k = int(r["k"])-1
        check(0<=k<len(old[field]),"Invalid shell or face")
        if name.startswith("E") and name!="E":
            check(name=="E"+r["component"],"Wrong radiation band")
        check(float(r["before"])==old[field][k] and (end is None or float(r["after"])==end[field][k]),
              "Mismatched endpoint")
        if mid is not None:
            check(float(r["mid"])==mid[field][k],"Mismatched internal stage")
        samples = [float(r[t]) for t in ("before","mid","after")]
        scale = float(r["scale"])
        factor = float(r["weight"])*(1-gamma)/(3*rtol)
        if name in ("u","w"):
            a,b,c = samples
            factor /= scale
        else:
            a,b,c = [log(v+scale) for v in samples]
        estimate = factor*abs((c-b)/(1-gamma)-(b-a)/gamma)
        # One ulp per transformed value, with the middle value used
        # twice. Allow for reciprocal multiplication in Julia.
        bound = factor*((ulp(c)+ulp(b))/(1-gamma)+(ulp(b)+ulp(a))/gamma)
        check(abs(estimate-float(r["value"]))<=bound+8*ulp(estimate),"Changed curvature")


if __name__=="__main__":
    audit(Path(sys.argv[1]),Path(sys.argv[2]),*sys.argv[3:])
