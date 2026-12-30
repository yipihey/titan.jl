"""Verify isolated TR-BDF2 probes against saved stages and the Run 110 archive."""
import csv
from math import isfinite
from pathlib import Path
import subprocess
import sys

from cloud_prefix import check_estimates, curvature, file_digest
from compare_cloud_states import read


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def reweight(peak, material, factor):
    """Exact maximum on unchanged stages for uniform E weight division."""
    if not (isfinite(peak) and 0 <= material <= peak and 1 <= factor < float("inf")):
        raise ValueError("invalid peak or divisor")
    return max(material, peak/factor)


def gas_term(p, states):
    # Independent unit-weight check for the observed log-coordinate peaks.
    name = p["material_family"]
    c = int(p["material_component"])
    k = int(p["material_k"])-1
    if name in ("T","rho"):
        field,scale = name,0.
    elif name=="x":
        field,scale = f"x_chem_{c}",.05 if c<=4 else .5
    else:
        raise ValueError(f"unexpected material coordinate {name}")
    values = [s[field][k] for s in states]
    curvature(dict(family=name,weight=1.,scale=scale,rtol=p["rtol"],value=p["material_value"],
                   before=values[0],mid=values[1],after=values[2]))
    return values


def compare(root,out):
    archive = {int(r["step"]):r for r in records(root/"step_errors.csv") if r["accepted"]=="true"}
    logs = records(out/"checks.csv")
    for step,row in zip((5310,5320,5326),records(out/"steps.csv"),strict=True):
        checks = [r for r in logs if int(r["step"])==step]
        if len(checks)!=1 or int(row["step"])!=step:
            raise ValueError("unexpected retry or probe order")
        check_estimates(checks,dict(mode="trbdf2",dt_s=row["dt"],error_estimate=row["err_est"],rejected_error=0))
        p,ref = checks[0],archive[step]
        for key in ("family","k","component","dt_s","rtol"):
            if ref[key]!=p[key]:
                raise ValueError(f"archive mismatch at step {step} in {key}")
        if p["family"]!="E":
            raise ValueError("expected radiation peak")
        end = out/f"end-{step}.h5"
        stage = out/f"stage-{step}.h5"
        saved = root/"ck"/f"ck_{step:09d}.h5"
        for group in ("/state","/controller"):
            subprocess.run(["h5diff","-q",saved,end,group,group],check=True)
        if p["value"]!=ref["value"]:
            raise ValueError("changed curvature estimate")
        paths = [root/"ck"/f"ck_{step-1:09d}.h5",stage,end,saved]
        data = [read(f,precise=True,include_h2=False) for f in paths]
        a,b,c,d = (s for _,_,s in data)
        if data[2][1]!=data[3][1] or not a["r"]==b["r"]==c["r"]==d["r"]:
            raise ValueError("different endpoint times or mesh")
        E = "E_"+p["component"]
        k = int(p["k"])-1
        if [float(p[key]) for key in ("before","mid","after")]!=[s[E][k] for s in (a,b,c)]:
            raise ValueError("inconsistent radiation stage")
        before,mid,after = gas_term(p,(a,b,c))
        peak,material = float(p["value"]),float(p["material_value"])
        def delta(field):
            return max(abs(x-y) for x,y in zip(c[field],d[field],strict=True))
        yield dict(step=step,archive_value=ref["value"],ratio=material/peak,
                   factor2=reweight(peak,material,2),factor4=reweight(peak,material,4),
                   material_before=before,material_mid=mid,material_after=after,
                   max_abs_T_K=delta("T"),max_abs_H2=delta("x_chem_2"),
                   max_abs_IR=delta("E_1"),max_abs_optical=delta("E_2"),
                   stage_sha256=file_digest(stage),end_sha256=file_digest(end),archive_sha256=file_digest(saved))


if __name__=="__main__":
    rows = list(compare(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
