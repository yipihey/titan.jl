"""Assess just the affine H₂ proposal using full-step checkpoints.

Usage: cloud_h2_screen.py RUN PREFIX FIRST LAST
For attempts FIRST through LAST, compare the cap from the preceding
accepted interval with the original first request. Only the affine
term is available without a replay of the TR stage.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_boundary_work import records
from cloud_prefix import attributes, history, pinned_provenance
from compare_cloud_states import checkpoint_config, read
from compare_cloud_window import molecular_terms


def screen(root,prefix,first,last):
    if not 2<=first<=last:
        raise ValueError("Expected at least one prior accepted step")
    pinned_provenance(root,prefix/"prefix.sha256",range(first-2,last+1))
    _,solver = history(prefix/"solver.csv",((k,None) for k in range(1,last+1)))
    requests = {int(r["step"]):float(r["dt_s"]) for r in records(prefix/"radiation_midpoints.csv")
                if int(r["check"])==1}
    def checkpoint(k):
        return root/"ck"/f"ck_{k:09d}.h5"
    config,_,before = read(checkpoint(first-2),precise=True)
    settings = checkpoint_config(config)["solver"]
    for k in range(first,last+1):
        base = checkpoint(k-1)
        cfg,_,now = read(base,precise=True)
        prev,row = solver[k-2:k]
        proposal = float(attributes(base,"/meta/dt_next")[0])
        if (prev["mode"]!="trbdf2" or row["mode"]!="trbdf2" or int(row["rejected_newton"])
                or cfg!=config or now["r"]!=before["r"] or requests[k]!=proposal):
            raise ValueError(f"Expected a full TR proposal on the same grid at {k}")
        pairs = zip(before["x_chem_2"],now["x_chem_2"],strict=True)
        values = [(molecular_terms(a,None,b,settings["dterr_rtol"])[0],i,a,b)
                  for i,(a,b) in enumerate(pairs,1)]
        e,shell,a,b = max(values,key=lambda x:x[0])
        limit = max(settings["dt_min"],float(prev["dt_s"])*(.9/math.sqrt(e))) if e else math.inf
        yield dict(step=k,proposal_s=proposal,shell=shell,before=a,after=b,indicator=e,
                   limit_s=limit,shorter=int(limit<proposal),rejected_error=int(row["rejected_error"]))
        before = now


if __name__=="__main__":
    root,prefix,first,last = sys.argv[1:]
    for i,row in enumerate(screen(Path(root),Path(prefix),int(first),int(last))):
        if i==0:
            out = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            out.writeheader()
        out.writerow(row)
