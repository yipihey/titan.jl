"""Compare per-shell endpoint storage with the archived branch ledgers."""
from itertools import groupby
from math import fsum, isfinite
from pathlib import Path
import sys

from compare_line_profiles import write_table
from graded_ledger import read
from graded_ledger import audit as audit_ledger
from graded_timestep import read as records

TERMS = ("thermal","mass_term","kinetic","turbulent","gravity","radiation")


def samples(folder,archive,label):
    source = folder/label
    history = records(archive/"history.csv")
    hashes = records(source/"checkpoints.csv")
    if len(hashes)!=len(history)+1:
        raise ValueError("Missing predecessor or endpoint")
    initial = records(archive.parent/"history.csv")[-1]
    for h,r in zip(hashes,[initial,*history],strict=True):
        if h["step"]!=r["step"] or h["sha"]!=r[label+"_sha"]:
            raise ValueError("Checkpoint mismatch")
    ledger = read(archive/(label+"_conservation.csv"))
    rows = groupby(read(source/"shells.csv"),lambda r:r["step"])
    for (step,group),entry,h in zip(rows,ledger,history,strict=True):
        shells = list(group)
        if step!=entry["step"] or step!=int(h["step"]) or [r["k"] for r in shells]!=list(range(1,210)):
            raise ValueError("Incomplete 209-shell history")
        if any(s["thermal"]!=s["ordinary"] or not all(map(isfinite,s.values())) for s in shells):
            raise ValueError("Standalone EOS differs from storage")
        difference = fsum([s[k] for s in shells for k in TERMS]+[-entry["dE_tot"]])
        yield shells,entry,difference


def compare(parent,trial):
    for (a,p,dp),(b,t,dt) in zip(parent,trial,strict=True):
        if p["step"]!=t["step"]:
            raise ValueError("Unmatched steps")
        def delta(key):
            return t[key]-p[key]
        def changes(key):
            return [y[key]-x[key] for x,y in zip(a,b,strict=True)]
        terms = {key:fsum(changes(key)) for key in TERMS}
        thermal = changes("thermal")
        restored = [x+y for x,y in zip(changes("shifted"),changes("offset"))]
        temps = changes("T")
        # Same outer ten shells as the earlier graded-cloud ledger test.
        scale = [s["spacing"]/s["shift_spacing"] for rows in (a,b) for s in rows[-10:]]
        # Secant of abs across the paired imbalances. Apply the same weight
        # to each signed contribution so cancellation is preserved.
        norm = abs(p["imbalance"])+abs(t["imbalance"])
        weight = (p["imbalance"]+t["imbalance"])/norm if norm else 0.
        yield dict(step=int(p["step"]),parent_error=dp,trial_error=dt,
                   weight=weight,
                   imbalance=delta("imbalance"),work=delta("flux_work"),sources=delta("src_net"),
                   line_gap=delta("h2_escaped_erg")-delta("h2_held_erg"),**terms,
                   gross=fsum(map(abs,thermal)),outer=fsum(thermal[-10:]),
                   outer_gross=fsum(map(abs,thermal[-10:])),outer_restored=fsum(restored[-10:]),
                   outer_restored_gross=fsum(map(abs,restored[-10:])),
                   outer_max_dT=max(map(abs,temps[-10:])),min_gain=min(scale),max_gain=max(scale))


def paired_stages(captures,folder,archive):
    """Check the two sign-changing intervals against the worker and endpoint audit."""
    steps = (698,699)
    def selected(label):
        data = captures/(label+"-terms")
        list(audit_ledger(data,steps,nz=209,control_only=True))
        ledger = {r["step"]:r for r in read(archive/(label+"_conservation.csv"))}
        for step in steps:
            row, = read(data/f"{step}.csv")
            for k in ("dE_tot","flux_work","src_net","imbalance","held_erg","escaped_erg"):
                if row[k]!=ledger[step].get(k,ledger[step].get("h2_"+k)):
                    raise ValueError("Replay and published energy differ")
        storage = {(s["step"],s["k"]):s for cells,_,_ in samples(folder,archive,label)
                   for s in cells if s["step"] in steps and s["k"]>=200}
        for row in read(data/"shells.csv"):
            if row["k"]>=200:
                s = storage[row["step"],row["k"]]
                if row["e"]!=s["e"] or row["T"]!=s["T"]:
                    raise ValueError("Different EOS or temperature")
                yield row,s
    for (a,p),(b,t) in zip(selected("parent"),selected("trial"),strict=True):
        diff = {k:b[k]-a[k] for k in ("mid","endpoint","radiation")}
        yield dict(step=int(a["step"]),k=int(a["k"]),**diff,net=fsum(diff.values()),
                   thermal=t["thermal"]-p["thermal"],spacing=p["spacing"],
                   restored=fsum((t["shifted"],-p["shifted"],t["offset"],-p["offset"])))


if __name__=="__main__" and sys.argv[1:2]==["--stages"]:
    write_table(sys.stdout,list(paired_stages(*map(Path,sys.argv[2:]))))
elif __name__=="__main__":
    folder,archive = map(Path,sys.argv[1:])
    write_table(sys.stdout,list(compare(*(samples(folder,archive,k) for k in ("parent","trial")))))
