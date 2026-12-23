"""Check instantaneous transport and the last TR-BDF2 H₂ stage against saved peaks."""
from math import fsum, isclose, ulp
from pathlib import Path
import sys

from central_h2_budget import B, C2
from cloud_prefix import file_digest
from collapse_clock import curvature
from compare_cloud_states import read, shell_volume
from graded_crossing import write
from graded_force_rate import face_value, flux
from graded_timestep import read as table


def balance(old,r,c):
    """Subtract x_gamma times continuity before forming the combined residual."""
    m = r["mass"]
    h = c["h"]
    xg = c["xg"]
    history = B*(old["mass"]/m)*(xg-c["x0"])
    adv = h*fsum((r["adv"],-xg*r["mass_rate"]))/m
    mix = h*r["mix"]/m
    early = xg-c["x0"]
    late = r["x"]-xg
    required = fsum((late,-history,-adv,-mix))
    return dict(early=early,late=late,history=history,adv=adv,mix=mix,
                required=required,raw_gap=required-c["raw"],conditional_gap=required-c["q"],
                raw_ratio=c["raw"]/c["q"] if c["q"] else None,linear_gap=c["linear"]-c["q"],
                endpoint_adv=(r["adv"]-r["x"]*r["mass_rate"])/m,
                endpoint_mix=r["mix"]/m,conditional_rate=c["q"]/h)


def verify(root,folder):
    peaks = {int(e["step"]):e for e in table(root/"step_errors.csv") if e["accepted"]=="true"}
    cache = {}
    data = {}
    for row in table(folder/"endpoint.csv"):
        i,k = int(row["step"]),int(row["k"])
        path = root/"ck"/f"ck_{i:09d}.h5"
        if i not in cache:
            sha = file_digest(path)
            _,_,z = read(path,precise=True,include_h2=False)
            if file_digest(path)!=sha:
                raise ValueError("Changed input")
            cache[i] = sha,z
        sha,z = cache[i]
        a = {key:float(v) for key,v in row.items() if key!="sha"}
        rho,u,r,x = (z[key] for key in ("rho","u","r","x_chem_2"))
        if (row["sha"]!=sha or (i,k) in data or x[k-1]!=a["x"] or rho[k-1]!=a["rho"]
                or z["T"][k-1]!=a["T"] or a["dt"]!=float(peaks[i]["dt_s"])):
            raise ValueError("Wrong checkpoint or shell")
        mass = rho[k-1]*shell_volume(r[k-1],r[k])
        rates = [flux(r,u,rho,j) for j in (k-1,k)]
        adv = [f*face_value(r,u,x,j) for f,j in zip(rates,(k-1,k))]
        # Allow equivalent product order and use the face scale near cancellation.
        if not isclose(mass,a["mass"],rel_tol=1e-14) or any(
                abs(left-right-a[key])>1e-14*(abs(left)+abs(right))
                for key,(left,right) in (("mass_rate",rates),("adv",adv))):
            raise ValueError("Different transport")
        data[i,k] = a
    remaining = {(i,k) for i,k in data if (i-1,k) in data and peaks[i]["family"]=="x"
                 and peaks[i]["component"]=="2" and int(peaks[i]["k"])==k}
    for row in table(folder/"increments.csv"):
        i,k = int(row["step"]),int(row["k"])
        remaining.remove((i,k))
        e = peaks[i]
        a,r = data[i-1,k],data[i,k]
        c = {key:float(v) for key,v in row.items()}
        if (c["x0"]!=a["x"] or c["h"]!=C2*r["dt"]
                or (c["x0"],c["xg"],r["x"])!=tuple(float(e[key]) for key in ("before","mid","after"))
                or not isclose(curvature(e),float(e["value"]),rel_tol=1e-10)
                or not isclose(c["raw"],c["h"]*r["chem"]/r["mass"],rel_tol=1e-14)):
            raise ValueError("Invalid peak")
        result = balance(a,r,c)
        if abs(result["conditional_gap"]+c["shift_ulp"]*ulp(r["x"]))>8*ulp(r["x"]):
            raise ValueError("Conditional abundance does not match stage balance")
        yield dict(step=i,k=k,**result)
    if remaining:
        raise ValueError("Missing increments")


if __name__=="__main__":
    root,folder = map(Path,sys.argv[1:])
    balance_rows = list(verify(root,folder))
    steps = {r["step"] for r in table(folder/"endpoint.csv")}
    peaks = [r for r in table(root/"step_errors.csv") if r["step"] in steps and r["accepted"]=="true"]
    if len(peaks)!=len(steps) or {r["step"] for r in peaks}!=steps or not balance_rows:
        raise ValueError("Expected complete step records and at least one H₂ peak")
    write(folder/"peaks.csv",peaks)
    write(folder/"balance.csv",balance_rows)
