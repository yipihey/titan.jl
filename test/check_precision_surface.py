"""Audit the Run 99 boundary against the pinned profiles and the angular IR power."""
from math import exp, fsum, pi
from pathlib import Path
import sys
import tomllib

from check_hot_background import A_RAD, C, YEAR, fluxes
from cloud_ledger_balance import consistent, rows
from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save
from refinement_cost import stamp


def check_estimator(root, path, last, s):
    """Compare the per-band trace against the managed step and both checkpoints."""
    solver, = (r for r in records(root/"pin/solver.csv") if int(r["step"])==last)
    before = read(checkpoint(root,last-1))[2]
    terms = list(records(path))
    by_name = {r["family"]:r for r in terms}
    check(len(terms)==len(by_name) and len(s["T"])==101, "Expected one complete cloud step")
    peak = max(float(r["value"]) for r in terms)
    check(peak==float(solver["error_estimate"]) and all(int(r["step"])==last and
          float(r["dt"])==float(solver["dt_s"]) and float(r["emax"])==peak for r in terms),
          "Replay does not reproduce the managed error")
    for g in range(1,7):
        group,edge = (by_name[f"{name}{g}"] for name in ("group","outer"))
        check(int(edge["k"])==101 and 0<=float(edge["value"])<=float(group["value"]),
              "Inconsistent edge and group errors")
        for row in (group,edge):
            i = int(row["k"])-1
            check(int(row["component"])==g and float(row["before"])==before[f"E_{g}"][i]
                  and float(row["after"])==s[f"E_{g}"][i], "Radiation history mismatch")


def report(root, clocks, data, out, start=1059):
    bands = list(rows(data/"bands99.csv"))
    check(len(bands)==12,"Expected two stages of six bands")
    last = int(bands[-1]["step"])
    check(last>start>=1059,"Missing branch interval")
    steps = range(start,last+1)
    pinned_provenance(root,root/"pin/prefix.sha256",steps)
    first = next(r for r in rows(clocks) if r["has_protostar"])
    check(first["step"]==576,"Unexpected flag time")
    cfg = tomllib.loads((root/"config.toml").read_text())["radiation"]
    bc = tomllib.loads((root/"boundary.toml").read_text())
    check(bc["rad_outer"]==cfg["outer_bc"]=="cmb" and bc["T_rad_outer"]==cfg["t_cmb"]==54.5
          and cfg["ngroups"]==6 and cfg["edges_ev"][:2]==[0.7551,11.2],"Unexpected bath")
    bath = A_RAD*cfg["t_cmb"]**4
    # The next term of the Planck tail is smaller by exp(-160).
    # The upper edge is above 2300 kT and underflows in binary64.
    x = cfg["edges_ev"][0]*(1.602176634e-12/(1.380649e-16*cfg["t_cmb"]))
    tail = 15/pi**4 * exp(-x) * (x**3+3*x*x+6*x+6)
    backgrounds = (bath,bath*tail,0.,0.,0.,0.)
    profiles = []
    diagnostics = (r for r in rows(root/"pin/diagnostics.csv") if r["step"]<=last)
    for step,diag in zip(steps,diagnostics,strict=True):
        _,time,s = read(checkpoint(root,step),precise=True)
        check(step==diag["step"] and time==stamp(diag,"time") and s["u"][-1]==bc["u_outer"],
              "Changed step, clock or inflow")
        excess = [fsum([e,-bath,lo])/bath for e,lo in zip(s["E_1"],s["ir_lo"],strict=True)]
        profiles.append(dict(step=step,since_flag_s=fsum((*time,-first["time_s"],-first["time_lo_s"])),
                             radius_cm=s["r"][-1],crossing_yr=s["r"][-1]/C/YEAR,
                             min_K=min(s["T"]),outer_K=s["T"][-1],outer_excess=excess[-1],
                             min_excess=min(excess),outer_comoving=s["F_1"][-1]))
    surface = fluxes(data/"flux99.csv",[1],profiles[-1])
    annuli = list(rows(data/"annuli.csv"))
    n = len(s["rho"])
    check(len(annuli)==2*n,"Missing sight lines")
    for i,stage in enumerate(surface):
        total = 0.
        for j,r in enumerate(annuli[i*n:(i+1)*n]):
            a,b = s["r"][j:j+2]
            check((r["theta"],r["j"],r["inner_cm"],r["outer_cm"])==(stage["theta"],j+1,a,b)
                  and r["depth"]>0 and exp(-r["depth"])==0 and r["excess"]>=-1,"Invalid ray")
            if i==1:
                check(r["rho"]==s["rho"][j],"Wrong tangent shell")
            flux = stage["incident"]*r["excess"]*(b-a)*(a+b)/s["r"][-1]**2
            consistent(r["flux"],flux,abs(flux),10)
            total += r["flux"]
            check(total==r["cumulative"],"Wrong enclosed flux")
        consistent(total,stage["angular"],abs(stage["angular"]),n)
    check([(r["step"],r["theta"],r["group"]) for r in bands]==
          [(last,t,g) for t in (.5,1.) for g in range(1,7)],"Incomplete band audit")
    for i,stage in enumerate(surface):
        block = bands[i*6:i*6+6]
        consistent(block[0]["net"],stage["net"],abs(stage["comoving"]),8)
        for r in block:
            g = int(r["group"])
            if i==1:
                check(r["energy"]==s[f"E_{g}"][-1] and r["comoving"]==s[f"F_{g}"][-1],
                      "Stage does not match checkpoint")
            # The fixed-bin dipole correction is below rounding at these edges.
            background = backgrounds[g-1]
            consistent(r["incident"],C*background/4,C*background/4,8)
            correction = bc["u_outer"]*(background+r["pressure"])
            consistent(r["comoving"]+correction,r["net"],abs(r["comoving"])+abs(correction),5)
    if (data/"errors.csv").is_file():
        check_estimator(root,data/"errors.csv",last,s)
    save(out,profiles)


if __name__=="__main__":
    if len(sys.argv) not in (5,6):
        raise SystemExit("Expected ROOT CLOCKS REPLAY NEW_CSV [FIRST_STEP]")
    report(*map(Path,sys.argv[1:5]),*map(int,sys.argv[5:]))
