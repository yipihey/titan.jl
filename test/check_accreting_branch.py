"""Audit the outward surface changes in a committed Eulerian branch.

First run with --source to verify checkpoints. A replay can use the saved
masses of the two bracketing faces with --samples.
"""
import argparse
from pathlib import Path
from math import fsum
from statistics import median
import tomllib

from check_surface_history import flow_history, YEAR
from cloud_centre import M_SUN
from cloud_common_time import clock, history, time
from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_forces import R_SUN
from compare_cloud_states import checkpoint_config, read
from compare_projection_window import records, save


def extract(root, pin, moves):
    steps = sorted({n for i in moves for n in (i-1,i)})
    pinned_provenance(root,pin/"prefix.sha256",steps)
    cfg = tomllib.loads((root/"config.toml").read_text())
    check(cfg["mesh"]["mode"]=="eulerian", "Expected fixed radii")
    grid = None
    for i,(j,k) in moves.items():
        for n in (i-1,i):
            raw,t,s = read(checkpoint(root,n),precise=True)
            if grid is None:
                grid = s["r"]
            check(grid==s["r"] and grid[0]==s["m"][0]==0 and checkpoint_config(raw)==cfg,
                  "Grid or settings changed")
            yield dict(step=n, time_s=t[0], time_lo_s=t[1], inner=j, outer=k,
                       r_in_cm=grid[j], r_out_cm=grid[k],
                       m_in=s["m"][j]/M_SUN, m_out=s["m"][k]/M_SUN)


def analyze(pin, out, *, source=None, samples=None):
    states, work = history(pin)
    rows = {int(float(r["step"])):{k:float(v) for k,v in r.items()} for r in states}
    start,stop = min(rows),max(rows)
    grid, mass, moves = {},{},{}
    for n,r in rows.items():
        j = int(r["j_surface"])-1
        check(r["has_protostar"]==1 and j>0 and j+1==r["j_surface"], "Invalid or absent protostar")
        if n>start:
            old = int(rows[n-1]["j_surface"])-1
            if old!=j:
                check(j==old+1,"Expected a single outward face change")
                moves[n] = old,j
    pairs = list(extract(source,pin,moves)) if source else list(records(samples))
    check(len(pairs)==2*len(moves)>0, "Unexpected number of switch samples")
    anchors = iter(pairs)
    for i,(j,k) in moves.items():
        for n in (i-1,i):
            r = rows[n]
            pair = {key:float(v) for key,v in next(anchors).items()}
            for face,key in ((j,"r_in_cm"),(k,"r_out_cm")):
                check(grid.setdefault(face,pair[key])==pair[key], "Changed face radius")
            check(pair["step"]==n and clock(pair)==clock(r) and (pair["inner"],pair["outer"])==(j,k)
                  and 0<grid[j]<grid[k]
                  and pair["m_out"]>=pair["m_in"]>0, "Unpaired surface sample")
            if n<i:
                check(pair["m_in"]==r["M_surface"] and pair["m_out"]==r["M_enclosed_shock"]
                      and grid[k]/R_SUN==r["R_accretion_shock"], "Wrong initial surface or shock")
            else:
                check(pair["m_out"]==r["M_surface"], "Wrong final surface")
            mass.setdefault(n,{}).update({j:pair["m_in"],k:pair["m_out"]})
    ledger = flow_history(rows,mass,grid,start,stop)
    switches = []
    for i,(j,k) in moves.items():
        dt = rows[i]["dt_s"]
        shift = mass[i][k]-mass[i][j]
        flow = mass[i][j]-mass[i-1][j]
        item = ledger[i-start-1]
        growth = rows[i]["M_surface"]-rows[i-1]["M_surface"]
        switches.append(dict(step=i,dt_s=dt,old_Rsun=grid[j]/R_SUN,new_Rsun=grid[k]/R_SUN,
                             change_Msun=growth,old_selection_Msun=shift,
                             new_selection_Msun=item["selection_solar"],
                             apparent_rate=growth*YEAR/dt,old_rate=flow*YEAR/dt,
                             new_rate=item["surface_inflow_rate"]))
    radiation = list(records(pin/"radiation_budget.csv"))
    for r,c in zip(radiation,work,strict=True):
        check(r["step"]==c["step"] and r["dt_s"]==c["dt_s"]
              and float(r["gross_erg"])/float(r["energy_erg"])==float(r["relative"]),
              "Inconsistent radiation record")
    peak = max(radiation,key=lambda r:float(r["relative"]))
    stages = list(records(pin/"h2_stages.csv"))
    check(len(stages)==2*len(work) and all(r["mode"]=="trbdf2" for r in work), "Expected paired stages")
    dt = float(time(states[-1])-time(states[0]))
    final = ledger[-1]
    summary = dict(first=start,last=stop,elapsed_s=dt,growth_Msun=final["surface_growth"],
                   shift_new_Msun=final["surface_shift"],
                   shift_old_Msun=fsum(s["old_selection_Msun"] for s in switches),
                   gmres=sum(int(r["gmres"]) for r in work),
                   rejected_newton=sum(int(r["rejected_newton"]) for r in work),
                   rejected_error=sum(int(r["rejected_error"]) for r in work),
                   outside_stages=sum(int(r["gmres"])-r["accepted"] for r in work),
                   max_h2_defect=max(float(r[k]) for r in stages for k in ("thermal","relative")),
                   h2_escape_erg=fsum(r["escape"] for r in work),
                   imbalance_erg=fsum(r["imbalance"] for r in work),
                   peak_step=peak["step"],peak=peak["relative"],
                   median_peak=median(float(r["relative"]) for r in radiation),
                   group2_count=sum(r["group"]=="2" for r in radiation))
    out.mkdir()
    for name,values in (("summary",[summary]),("switches",switches),("samples",pairs),("surface",ledger)):
        save(out/(name+".csv"),values)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pin",type=Path)
    parser.add_argument("out",type=Path)
    origin = parser.add_mutually_exclusive_group(required=True)
    origin.add_argument("--source",type=Path)
    origin.add_argument("--samples",type=Path)
    if not __debug__:
        parser.error("Enable assertions for the independent surface check")
    analyze(**vars(parser.parse_args()))
