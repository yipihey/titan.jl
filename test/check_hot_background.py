"""Check signed IR fluxes, departures from the bath and two-part clocks for Run 98."""
import csv
from math import fsum, pi
from pathlib import Path
import sys
import tomllib

from cloud_ledger_balance import consistent, rows
from cloud_spectrum import check
from compare_cloud_states import read, checkpoint_config
from compare_projection_window import save

C = 2.99792458e10
A_RAD = 4*5.670374419e-5/C
YEAR = 365.25*86400


def snapshot(sample, out, *, steps=(0,200,490,576,706,789,790,800)):
    check(steps and steps[0]==0 and sorted(set(steps))==list(steps), "Expected ordered snapshots from step zero")
    clocks = list(rows(sample/"clocks.csv"))
    check([r["step"] for r in clocks]==list(range(steps[-1]+1)), "Missing clock")
    origin = next(r for r in clocks if r["has_protostar"]==1)
    bc = tomllib.loads((sample/"boundary.toml").read_text())
    t = bc["T_rad_outer"]
    bath = A_RAD*t**4
    first = None
    profiles = []
    for step in steps:
        cfg,clock,s = read(sample/"ck"/f"ck_{step:09d}.h5",precise=True)
        rec = clocks[step]
        check(clock==(rec["time_s"],rec["time_lo_s"]), "Checkpoint time mismatch")
        rad = checkpoint_config(cfg)["radiation"]
        check(rad["t_cmb"]==t==54.5 and rad["edges_ev"][:2]==[0.7551,11.2] and rad["matched_ir"],
              "Unexpected bath or group edges")
        if first is None:
            first = cfg,s["r"]
        check(first==(cfg,s["r"]) and bc["u_outer"]==s["u"][-1], "Changed cloud or inflow")
        excess = [fsum((e,-bath,lo))/bath for e,lo in zip(s["E_1"],s["ir_lo"],strict=True)]
        delta = fsum((*clock,-origin["time_s"],-origin["time_lo_s"]))
        profiles.append(dict(step=step,flag_step=int(origin["step"]),since_flag_s=delta,
                             crossing_yr=s["r"][-1]/C/YEAR,radius_cm=s["r"][-1],T_min=min(s["T"]),
                             T_outer=s["T"][-1],min_excess=min(excess),outer_excess=excess[-1],
                             ratio32=1+excess[31],comoving=s["F_1"][-1]))
    save(out/"profiles.csv",profiles)
    check(profiles[0]["comoving"]==-(4/3)*bath*bc["u_outer"],"Incorrect initial dipole")
    return profiles


def fluxes(path,parts,snap,*,counts=None):
    records = list(rows(path))
    if counts is None:
        counts = {n:n for n in parts}
    check([(r["parts"],r["seq"],r["theta"]) for r in records]==
          [(n,i,h) for n in parts for i in range(1,counts[n]+1) for h in (.5,1.)],"Incomplete stages")
    for r in records:
        check(r["T"]==54.5 and r["bath"]==A_RAD*54.5**4 and r["incident"]==C*r["bath"]/4,
              "Changed incident flux")
        consistent(r["A"],4*pi*snap["radius_cm"]**2,r["A"],3)
        consistent(r["advection"],r["u"]*r["bath"],abs(r["advection"]),3)
        consistent(r["energy"],r["A"]*r["net"]*r["seconds"],abs(r["energy"]),3)
        consistent(r["defect"],r["A"]*r["mismatch"]*r["seconds"],abs(r["defect"]),3)
        terms = [r[k] for k in ("comoving","pressure","advection","band_edge")]
        # Each contribution goes through multiplication and division by area.
        consistent(fsum(terms),r["net"],sum(map(abs,terms)),2*len(terms))
        consistent(r["net"]-r["angular"],r["mismatch"],abs(r["net"])+abs(r["angular"]),3)
        check(r["net"]>0 and r["angular"]>0, "Expected outward IR in this replay")
    return records


def report(archive,data,out):
    out.mkdir()
    profiles = snapshot(archive/"sample",out)
    live = fluxes(data/"step790.csv",[1],profiles[-2])
    check(live[-1]["comoving"]==profiles[-2]["comoving"],"Wrong Run 98 endpoint")
    stage = fluxes(data/"background.csv",[1,2,4],profiles[-1])
    with (data/"zones.csv").open() as f:
        zones = [r for r in csv.DictReader(f) if r["mode"]=="original" and int(r["k"])>=92]
    groups = [r for r in rows(archive/"original-budget"/"groups.csv") if r["k"]>=92]
    results = []
    for n in (1,2,4):
        q = [r for r in stage if r["parts"]==n]
        outer = [r for r in zones if int(r["bins"])==n]
        fields = [r for r in groups if r["bins"]==n]
        check(len(outer)==10*n and len(fields)==60*n, "Missing envelope rows")
        def absolute(key):
            return fsum(abs(float(r[h+"_"+key])) for r in outer for h in ("tr","bdf"))
        results.append(dict(parts=n,seconds=fsum(r["seconds"] for r in q),
                            energy=fsum(r["energy"] for r in q),
                            abs_defect=fsum(abs(r["defect"]) for r in q),
                            gas=absolute("gas"),rad=absolute("rad"),
                            all_groups=fsum(abs(r[h]) for r in fields for h in ("tr","bdf")),
                            ir=fsum(abs(r[h]) for r in fields if r["g"]==1 for h in ("tr","bdf")),
                            max_flux_gap=max(abs(r["mismatch"]) for r in q)))
    save(out/"surface.csv",results)
    uniform = list(rows(data/"uniform.csv"))
    check(len(uniform)==36,"Missing uniform bath controls")
    for n in (8,32,101):
        for tau in (3.7e-10,1e-4):
            for speed in (0.,-294748.):
                samples = {r["source_ratio"]:r["outer_row"] for r in uniform
                           if (r["shells"],r["tau"],r["u"])==(n,tau,speed)}
                # At the trial dipole the row is minus the target angular flux.
                check(samples[.99]>abs(samples[1]) and samples[1.01]<-abs(samples[1]),
                      "Signed incoming or outgoing response lost")


if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
