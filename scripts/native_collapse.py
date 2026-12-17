"""Audit complete native TR-BDF2 cloud histories across verified restarts.

python3 -B scripts/native_collapse.py FIRST [BRANCH ...] [--stop STEP]
Select a committed prefix for a live last segment with --stop. Reports on
standard output are CSV. Requires h5dump, h5diff and Python 3.11+.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys
import tomllib

from cloud_heat import M_SUN, powers
from cloud_chemistry import measure
from cloud_central_h2 import profile_terms
from cloud_density import audit_gravity
from cloud_prefix import continuation_step, file_digest, history, valid_advance
from cloud_resolution import resolution
from compare_cloud_forces import check_gravity, snapshot, through_radius
from compare_cloud_states import shell_volume
from force_window import G
from lw_budget import band, endpoint, shares


def verify_lines(stages, energy, dt, tol):
    """Recover the step integral from the two independently logged H2 stages."""
    gamma = 2-math.sqrt(2)
    b = (1-gamma)**2/(gamma*(2-gamma))
    c = (1-gamma)/(2-gamma)
    for key in ("held","escaped"):
        mid, end = [float(row[key+"_erg_s"]) for row in stages]
        predicted = dt*(gamma*(1+b)*mid+c*end)
        if not math.isfinite(predicted) or predicted!=float(energy["h2_"+key+"_erg"]):
            raise ValueError("H2 quadrature mismatch")
    defects = [float(row[k]) for row in stages for k in ("thermal","relative")]
    if not all(0<=x<=tol for x in defects):
        raise ValueError("Unconverged H2 exchange")
    return max(defects)


def centre(snap, step, dt, first):
    """Endpoint quantities in the fixed sphere ending at the first interior face."""
    f, s = snap.frame, snap.state
    sample = measure(f,dict(step=step,t_s=snap.time,dt_s=dt),s,0)
    rates = profile_terms(s,f["cv_Dmix"][0],sample["net"],sample["nH_tot"])
    return dict(r1_cm=first["outer_cm"],mass1_g=snap.mass[0],u1_cm_s=s["u"][1],
                jeans1_over_dr=first["jeans_over_dr"],mach1=f["cv_mach"][0],
                tau1_group1=10**f["logtau_1"][0],T1_minus_T2=s["T"][0]-s["T"][1],
                rho1_over_rho2=s["rho"][0]/s["rho"][1],x1_minus_x2=s["x_chem_2"][0]-s["x_chem_2"][1],
                endpoint_chem_s=rates["chemistry_s"],endpoint_advection_s=rates["advection_s"],
                endpoint_mixing_s=rates["mixing_s"],endpoint_total_s=rates["total_s"])


def measures(snap, step, dt, bc, m0, face, group, *, central=False, mass_closure=False):
    f,s = snap.frame,snap.state
    # The Newton mass row is an independent unknown. Separate force
    # reconstruction from density closure when explicitly requested.
    if mass_closure:
        closure = audit_gravity(snap,bc["ext_halo"])
    else:
        check_gravity(snap,bc["ext_halo"])
        closure = {}
    r = s["r"]
    # The Eulerian centre has exactly zero area. Its wall velocity
    # is a solved unknown, so report its residual independently.
    if r[0]!=0 or s["u"][-1]!=bc["u_outer"] or not bc["u_outer"]<0:
        raise ValueError("Expected a regular origin and prescribed inflow")
    mdot = -4*math.pi*r[-1]**2 * bc["rho_outer"] * bc["u_outer"]
    expected = math.fsum((m0,snap.time*mdot,snap.time_lo*mdot))
    gas = math.fsum(snap.mass)
    profile = list(resolution(step,snap))
    jeans = [(v["jeans_over_dr"],v["zone"]) for v in profile if v["jeans_over_dr"] is not None]
    ratio,zone = min(jeans,default=(None,None))
    peak = max(s["rho"])
    tff = math.sqrt(3*math.pi/(32*G*peak))
    loss = [max(0.,q)*shell_volume(a,b) for q,a,b in zip(f["h2_line_net"],r[:-1],r[1:],strict=True)]
    cooling = math.fsum(loss)
    budgets = powers(f,s,len(s["rho"]))
    force = through_radius(snap,face)
    return dict(T_c=s["T"][0],rho_c=s["rho"][0],peak_zone=s["rho"].index(peak)+1,
                rho_peak=peak,dt_over_peak_tff=dt/tff,min_jeans_cells=ratio,jeans_zone=zone,
                resolved_jeans_samples=len(jeans),xH2_c=s["x_chem_2"][0],xHD_c=s["x_chem_6"][0],
                xHp_c=s["x_chem_1"][0],max_lw_share=shares(f,group)["max_lw_share"],
                gas_msun=gas/M_SUN,mass_residual=(gas-expected)/expected,
                core_face=face,core_radius_cm=r[face],core_msun=force["mass_g"]/M_SUN,
                core_pressure=force["pressure"],core_advection=force["advection"],
                core_net=force["net"],core_force_closure=force["closure"],
                wall_cm_s=s["u"][0],wall_dt_over_r1=s["u"][0]*dt/r[1],
                first_g=f["mom_gravity"][0],first_pressure=f["mom_pressure"][0],
                first_net=f["mom_net"][0],peak_w_cm_s=max(map(abs,s["w"])),
                peak_Pt_over_P=max(f["cv_PtP"]),peak_mach=max(f["cv_mach"]),
                positive_conv_erg_s=budgets["heating_erg_s"],
                h2_loss_erg_s=budgets["h2_loss_erg_s"],h2_out_erg_s=budgets["h2_out_erg_s"],
                peak_h2_share=max(loss)/cooling if cooling else None,
                peak_h2_zone=loss.index(max(loss))+1 if cooling else None,
                **(centre(snap,step,dt,profile[0]) if central else {}), **closure)


def audit(runs,stop=None,*,lw=False,central=False,mass_closure=False):
    origin = runs[0]
    initial = snapshot(origin,0)
    bc = tomllib.loads((origin/"boundary.toml").read_text())
    if bc["outer_kind"]!="inflow" or bc["inner_kind"]!="wall" or initial.time or initial.time_lo:
        raise ValueError("Expected a new cloud with a wall centre and inflow exterior")
    group,factor = band(initial.config["radiation"]["edges_ev"])
    # The pressure fit covers complete shells through the first face
    # enclosing the requested mass. Follow this *radius* as mass flows in.
    args = json.loads((origin/"provenance.json").read_text())["args"]
    requested = float(args[args.index("--support-msun")+1])
    face = next(i for i,x in enumerate(initial.state["m"]) if x>=requested*M_SUN)
    start,previous = 0,(0.,0.)
    for leg,run in enumerate(runs):
        if leg and continuation_step(runs[leg-1],run)!=start:
            raise ValueError("Discontinuous restart")
        latest = tomllib.loads((run/"latest.toml").read_text())
        last = latest["step"]
        if not latest["file"]==f"ck_{last:09d}.h5" or file_digest(run/"ck"/latest["file"])!=latest["sha256"]:
            raise ValueError("Latest checkpoint changed")
        if leg==len(runs)-1 and stop is not None:
            if not start<stop<=last:
                raise ValueError("Stop must be within the last committed segment")
            last = stop
        ids = range(start+1,last+1)
        def rows(file,keys=(None,)):
            return history(run/file,((i,key) for i in ids for key in keys))[1]
        stages = rows("h2_stages.csv",("midpoint","endpoint"))
        for i,row,energy in zip(ids,rows("solver.csv"),rows("conservation.csv"),strict=True):
            dt = float(row["dt_s"])
            snap = snapshot(run,i,initial_root=origin)
            clock = snap.time,snap.time_lo
            if (row["mode"]!="trbdf2" or clock!=(float(row["time_s"]),float(row["time_lo_s"]))
                    or not valid_advance(previous,clock,dt)):
                raise ValueError(f"Unexpected mode or time at step {i}")
            previous = clock
            pair = stages[2*(i-start-1):2*(i-start)]
            defect = verify_lines(pair,energy,dt,snap.config["solver"]["h2_coupling_tol"])
            measurements = measures(snap,i,dt,bc,math.fsum(initial.mass),face,group,
                                    central=central,mass_closure=mass_closure)
            if lw:
                values = endpoint(snap.frame,snap.state,dt,group,factor)
                measurements.update({"lw_"+k:v for k,v in values.items()})
            yield dict(segment=leg,**row,**measurements,h2_defect=defect,
                       h2_solves=sum(int(r["solves"]) for r in pair),
                       h2_escaped_erg=energy["h2_escaped_erg"],h2_held_erg=energy["h2_held_erg"],
                       imbalance_erg=energy["imbalance"],rel_imbalance=energy["rel_imbalance"])
        start = last


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs",nargs="+",type=Path)
    parser.add_argument("--stop",type=int)
    parser.add_argument("--lw",action="store_true",help="Include endpoint LW energy and unshielded rate")
    parser.add_argument("--central",action="store_true",help="Include central resolution and instantaneous H₂ rates")
    parser.add_argument("--mass-closure",action="store_true",
                        help="Require gravity from saved mass and report every step with a density-based discrepancy")
    args = parser.parse_args()
    data = list(audit(args.runs,args.stop,lw=args.lw,central=args.central,mass_closure=args.mass_closure))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
