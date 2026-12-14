"""Verify the control and HD radiation sensitivity from cloud_hd_loss.jl.

Usage: compare_hd_loss.py RUN PIN CONTROL OMIT OUTPUT
Supply two completed diagnostic directories and a fresh output path.
"""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from abn02_compare import ROOT, YEAR, interpolate, profiles, snapshot
from cloud_boundary_work import records
from cloud_line_budget import budgets
from cloud_prefix import INPUTS, collect, file_digest, pinned_provenance

END = 69


def verify(trial, mode, root, pin, source):
    doc = tomllib.loads((trial/"probe.toml").read_text())
    if (doc["model"]!=mode or not doc["diagnostic_only"] or doc["source_provenance"]!=source
            or doc["prefix_sha256"]!=file_digest(pin)
            or doc["script_sha256"]!=file_digest(ROOT/"scripts/cloud_hd_loss.jl")):
        raise ValueError("Wrong solver probe")
    for name in INPUTS[:-1]:
        if file_digest(trial/name)!=file_digest(root/name):
            raise ValueError("Changed inputs")
    stop = tomllib.loads((trial/"latest.toml").read_text())["step"]
    files = collect(trial,stop,input_files=(*INPUTS[:-1],"probe.toml"))
    control = mode=="control"
    if control and stop!=END:
        raise ValueError("Control missed the endpoint")
    for k in range(stop+1 if control else 1):
        file = f"ck/ck_{k:09d}.h5"
        subprocess.run(["h5diff","-q",root/file,trial/file],check=True)
    if control:
        original = collect(root,END)
        for name in ("diagnostics.csv","conservation.csv","h2_stages.csv","radiation_budget.csv"):
            if files[name]!=original[name]:
                raise ValueError(f"Control differs in {name}")
    return doc,files


def vertices():
    # The innermost measured mass is slightly different for velocity.
    with (ROOT/"data/abn02_red_fig2.csv").open() as stream:
        first = {}
        for r in csv.DictReader(line for line in stream if not line.startswith("#")):
            first.setdefault(r["curve"],float(r["x"]))
    return first


def history(trial, target):
    sample = vertices()
    gas = records(trial/"diagnostics.csv")
    next(gas)
    escaped,errors = [],[]
    for r,b in zip(gas,budgets([trial]),strict=True):
        i = b["step"]
        snap = snapshot(trial,i)
        s = snap.state
        if ((snap.time,snap.time_lo)!=(b["time_s"],b["time_lo_s"]) or
                float(r["T_c"])!=s["T"][0] or int(float(r["step"]))!=i):
            raise ValueError("Mismatched time or gas state")
        curves = profiles(snap)
        def at(curve):
            value = interpolate(*curves[curve],sample[curve])
            if value is None:
                raise ValueError("Missing inner mass sample")
            return value
        escaped.append(b["escaped_erg"])
        errors.append(abs(b["imbalance_erg"]))
        yield dict(step=i,time_s=snap.time,time_lo_s=snap.time_lo,year=snap.time/YEAR,
                   dt_s=r["dt_s"],rho_c=s["rho"][0],T_c=s["T"][0],
                   xH2=s["x_chem_2"][0],xHD=s["x_chem_6"][0],origin_u_cm_s=s["u"][0],
                   outward_m_s=max(0.,max(s["u"][1:-1]))/100,
                   inner_T_K=10**at("T_M"),inner_H2_mass_fraction=10**at("fH2_M"),
                   inner_u_m_s=1000*at("vr_M"),escaped_erg=math.fsum(escaped),
                   absolute_imbalance_erg=math.fsum(errors),above_red=int(s["rho"][0]>=target))


def write_csv(path, rows):
    with path.open("x") as out:
        w = csv.DictWriter(out,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def compare(root,pin,control,omit,out):
    source = pinned_provenance(root,pin,range(END+1))
    out.mkdir()
    selected = []
    age = params = None
    early = []
    for mode,trial in (("control",control),("omit_hd_radiation",omit)):
        doc,files = verify(trial,mode,root,pin,source)
        del doc["model"]
        if params is not None and doc!=params:
            raise ValueError("Different sensitivity parameters")
        params = doc
        rows = list(history(trial,doc["density_g_cm3"]))
        early.append([r for r in rows if r["year"]<=15000])
        if age is None:
            age = rows[-1]["time_s"]
        at_age, = [r for r in rows if r["time_s"]==age]
        selected.append(dict(mode=mode,event="age",**at_age))
        above = next((i for i,r in enumerate(rows) if r["above_red"]),None)
        if above is not None:
            if above==0:
                raise ValueError("Missing lower density bracket")
            for i,label in ((above-1,"below"),(above,"above")):
                selected.append(dict(mode=mode,event=label,**rows[i]))
        write_csv(out/(mode+".csv"),rows)
        (out/(mode+".sha256")).write_bytes(files["prefix.sha256"])
    write_csv(out/"comparison.csv",selected)
    # Compare only samples at identical times, including the residual clock.
    right = {(r["time_s"],r["time_lo_s"]):r for r in early[1]}
    common = []
    for r in early[0]:
        other = right.get((r["time_s"],r["time_lo_s"]))
        if other:
            common.append(dict(year=r["year"],control=r["step"],omit=other["step"],
                               **{"delta_"+k:other[k]-r[k] for k in
                                  ("T_c","inner_T_K","inner_u_m_s","outward_m_s")}))
    if not common:
        raise ValueError("No common startup clocks")
    write_csv(out/"startup.csv",common)


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:]))
