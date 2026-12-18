"""Reconcile coupled thermal rows and the independent energy ledger at step 624."""
from math import fsum, isfinite
from pathlib import Path
import sys

from check_density_step import read
from check_formation_transport import closure
from cloud_common_time import time
from compare_projection_window import save


def thermal(cell,held,tol):
    """Count each group once. All terms here include the TR-BDF2 weight."""
    combined = cell["combined"]
    if combined not in (0,1) or not cell["acoustic"]>0:
        raise ValueError("Invalid row type or acoustic scale")
    duration = cell["seconds"]
    actual = held["residual"]*duration
    line = held["loss"]*duration
    rad = cell["radiation"]
    gas = actual - combined*rad
    if cell["actual"]!=held["residual"] or cell["loss"]!=held["loss"]:
        raise ValueError("Reassembled row differs from accepted stage")
    if abs(gas)>tol*cell["acoustic"]:
        raise ValueError("Unclosed gas row")
    return dict(actual=actual,line=line,gas=gas,separate=(1-combined)*rad,
                combined=combined*rad,relative=abs(gas)/cell["acoustic"])


def compare(root,stage):
    parts = list(read(stage/"parts.csv"))
    cells = list(read(stage/"cells.csv"))
    names = ["control","area","tight_control","tight_area"]
    if [p["name"] for p in parts]!=names or len(cells)!=len(names)*202:
        raise ValueError("Wrong trial set")
    original = {}
    for p in parts:
        name = p["name"]
        s, = read(root/name/"sequence.csv")
        r, = read(root/name/"radiation.csv")
        if name=="control":
            clock = time(s)
            span = s["dt_s"]
        tol = 1e-7 if name.startswith("tight_") else 1e-6
        if (s["step"]!=624 or s["step"]!=r["step"] or time(s)!=clock
            or not span==s["dt_s"]==r["dt_s"]==p["dt"]
            or p["newton_tol"]!=tol or p["h2_coupling_tol"]!=1e-6):
            raise ValueError("Changed interval or tolerance")
        group = [c for c in cells if c["name"]==name]
        base = name.removeprefix("tight_")
        endpoint = [c for c in group if c["j"]==2]
        if base==name:
            original[base] = endpoint
        change = max(abs(a["T_K"]-b["T_K"]) for a,b in zip(original[base],endpoint,strict=True))
        rows = []
        ids = [(j,k) for j in (1,2) for k in range(1,102)]
        for key,c,h in zip(ids,group,read(root/name/"held.csv"),strict=True):
            if not key==(c["j"],c["k"])==(h["j"],h["k"]) or h["step"]!=624:
                raise ValueError("Misaligned stage rows")
            rows.append(thermal(c,h,tol))
        def total(key):
            return fsum(x[key] for x in rows)
        gross = fsum(c["gross"] for c in group)
        closure([gross,-r["absolute_erg"]],gross)
        closure([total("separate"),total("combined"),-r["signed_erg"]],gross)
        closure([total("line"),-s["held_erg"]],fsum(abs(x["line"]) for x in rows))
        closure([p["dE"],-s["dE_tot"]],p["abs_dE"])
        if s["dE_tot"]+s["flux_work"]-s["src_net"]!=s["imbalance"]:
            raise ValueError("Inconsistent ledger")
        scale = fsum(abs(s[k]) for k in ("dE_tot","flux_work","src_net"))
        terms = dict(actual=total("actual"),separate=total("separate"),
                     line=s["escaped_erg"]-s["held_erg"],
                     **{k:p[k] for k in ("gas_store","rad_store","momentum","gravity")})
        peak = max(range(len(rows)), key=lambda i: abs(rows[i]["actual"]+rows[i]["separate"]))
        # Descriptive window selected after locating the largest residuals.
        # Retain all shells so the comparison can be repeated on any subset.
        outer = [(c,x["actual"]+x["separate"]) for c,x in zip(group,rows) if c["k"]>=90]
        if not all(c["spacing"]>0 and c["combined"]==0 for c,_ in outer):
            raise ValueError("Unexpected exterior scale or row")
        result = dict(name=name,tol=tol,seconds=span,newton=s["accepted_newton"],gmres=s["gmres"],
                      rejects=s["rejected_newton"]+s["rejected_error"],transfers=s["transfers"],
                      imbalance=s["imbalance"],relative=abs(s["imbalance"])/scale,**terms,
                      remainder=s["imbalance"]-fsum(terms.values()),gas=total("gas"),
                      combined=total("combined"),combined_count=sum(c["combined"] for c in group),
                      gas_peak=max(x["relative"] for x in rows),radiation_peak=r["relative"],
                      outer=fsum(q for _,q in outer),outer_abs=fsum(abs(q) for _,q in outer),
                      all_abs=fsum(abs(x["actual"]+x["separate"]) for x in rows),
                      unchanged=sum(c["lower"]==c["upper"]==0 for c,_ in outer),
                      below_half=sum(abs(q)<0.5*c["spacing"] for c,q in outer),
                      largest_spacing_ratio=max(abs(q)/c["spacing"] for c,q in outer),
                      delta_T_K=change,j=ids[peak][0],k=ids[peak][1],
                      peak=rows[peak]["actual"]+rows[peak]["separate"])
        if not all(isfinite(v) for k,v in result.items() if k!="name"):
            raise ValueError("Nonfinite budget")
        yield result


if __name__=="__main__":
    root,stage,out = map(Path,sys.argv[1:])
    save(out,compare(root,stage))
