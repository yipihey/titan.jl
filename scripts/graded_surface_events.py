"""Resolve the six-face search in physical distance on three fixed nested grids."""
from itertools import groupby
from math import log
from pathlib import Path
import sys

from compare_line_profiles import write_table
from graded_ledger import read
from graded_surface import audit


def track(root,folder):
    profiles = groupby(read(folder/"zones.csv"),key=lambda r:r["step"])
    next(profiles)  # audit starts with the first pair of adjacent states
    for result,(step,group) in zip(audit(root,folder),profiles,strict=True):
        z = list(group)
        sub,sonic = result["sub"],result["sonic"]
        if step!=result["step"] or sub<2 or sonic<=sub or sub+6>len(z):
            raise ValueError("Need an interior sonic crossing and six search faces")
        r0 = z[sub-2]["r"]
        r1 = z[sonic-2]["r"]
        limit = z[sub+6-2]["r"]
        rho,x = result["rho"],result["xH2"]
        yield dict(nz=len(z),step=int(step),rho=rho,T=result["T"],xH2=x,
                   central=int(rho>=1e-3 or (rho>=1e-4 and x<0.25)),
                   formed=result["formed"],sub=sub,sonic=sonic,faces=sonic-sub,
                   slow_Rsun=r0,limit_Rsun=limit,sonic_Rsun=r1,
                   log_span=log(r1/r0),log_limit=log(limit/r0),
                   mach=result["mach"],span=result["span"],local=result["local"],
                   density_jump=result["density_jump"],density_rate=result["density_rate"])


def events(rows):
    selected = set()
    for i,(a,b) in enumerate(zip(rows,rows[1:])):
        if a["central"]!=b["central"] or a["formed"]!=b["formed"]:
            selected.update((i,i+1))
    if not selected or rows[0]["central"] or not any(r["central"] for r in rows):
        raise ValueError("Need a bracketed central transition")
    return [rows[i] for i in sorted(selected)]


if __name__=="__main__":
    if len(sys.argv)!=7:
        raise SystemExit("Expected RUN106 PROFILE106 RUN107 PROFILE107 RUN108 PROFILE108")
    inputs = list(map(Path,sys.argv[1:]))
    table = [r for root,folder in zip(inputs[::2],inputs[1::2])
             for r in events(list(track(root,folder)))]
    write_table(sys.stdout,table)
