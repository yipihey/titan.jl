"""Resolve the six-face search in physical distance on three fixed nested grids."""
from math import isfinite, log
from pathlib import Path
import sys

from compare_line_profiles import write_table
from graded_surface import audit


def track(root,folder,*,history=False):
    for result,z,d in audit(root,folder,with_profiles=True):
        sub,sonic = result["sub"],result["sonic"]
        if sub<2 or sonic<=sub or sub+6>len(z):
            raise ValueError("Need an interior sonic crossing and six search faces")
        r0 = z[sub-2]["r"]
        r1 = z[sonic-2]["r"]
        limit = z[sub+6-2]["r"]
        rho,x = result["rho"],result["xH2"]
        row = dict(nz=len(z),step=result["step"],rho=rho,T=result["T"],xH2=x,
                   central=int(rho>=1e-3 or (rho>=1e-4 and x<0.25)),
                   formed=result["formed"],sub=sub,sonic=sonic,faces=sonic-sub,
                   slow_Rsun=r0,limit_Rsun=limit,sonic_Rsun=r1,
                   log_span=log(r1/r0),log_limit=log(limit/r0),
                   mach=result["mach"],span=result["span"],local=result["local"],
                   density_jump=result["density_jump"],density_rate=result["density_rate"])
        if history:
            row.update(result)
            row.update(core_Rsun=float(d["R_hydrostatic"]),
                       reported=int(isfinite(float(d["R_accretion_shock"]))))
        yield row


def events(rows):
    selected = set()
    for i,(a,b) in enumerate(zip(rows,rows[1:])):
        if a["central"]!=b["central"] or a["formed"]!=b["formed"]:
            selected.update((i,i+1))
    if not selected or rows[0]["central"] or not any(r["central"] for r in rows):
        raise ValueError("Need a bracketed central transition")
    return [rows[i] for i in sorted(selected)]


if __name__=="__main__":
    history = sys.argv[1:2]==["--history"]
    inputs = list(map(Path,sys.argv[2 if history else 1:]))
    if len(inputs)!=6:
        raise SystemExit("Expected [--history] RUN106 PROFILE106 RUN107 PROFILE107 RUN108 PROFILE108")
    table = []
    for root,folder in zip(inputs[::2],inputs[1::2]):
        rows = list(track(root,folder,history=history))
        table.extend(rows if history else events(rows))
    write_table(sys.stdout,table)
