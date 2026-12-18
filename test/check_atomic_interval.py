"""Compare a free adaptive replay with a pinned, uninterrupted accretion history."""
from math import fsum, pi
from pathlib import Path
import sys
import tomllib

from check_accepted_exchange import audit as exchange
from check_atomic_work import work
from check_growth_window import trajectory
from check_thermal_grid import lw_history, profiles
from cloud_centre import M_SUN
from cloud_common_time import enclosed_mass, history, time
from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp


def rates(root,initial,ends,duration):
    grid=initial["r"]
    check(grid[0]==0 and initial["m"][0]==0,"Need a grid containing the origin")
    start=enclosed_mass(initial)
    bc=tomllib.loads((root/"boundary.toml").read_text())
    check(bc["outer_kind"]=="inflow" and bc["inner_kind"]=="wall","Unexpected boundary")
    expected=-4*pi*grid[-1]**2*bc["rho_outer"]*bc["u_outer"]*duration/M_SUN
    for name,endpoint in ends.items():
        _,_,state=read(endpoint,precise=True)
        check(state["r"]==grid,"Moving grid")
        for j,(lo,hi) in enumerate(zip(start,enclosed_mass(state),strict=True),1):
            gain=float(hi-lo)
            yield dict(path=name,face=j+1,r_cm=grid[j],gain_msun=gain,
                       rate_msun_yr=gain/duration*31557600,
                       imposed_msun=expected if j==len(start) else None,
                       boundary_error=(gain-expected)/expected if j==len(start) else None)


def totals(name,steps,rad_path):
    result=summary(name,steps)
    check(result["be"]==0,"Unexpected BE step")
    rad=list(records(rad_path))
    for row,s in zip(rad,steps,strict=True):
        check(all(row[k]==s[k] for k in ("step","dt_s","absolute_erg")),"Unmatched radiation ledger")
    def peak(field):
        return max(float(s[field]) for s in steps)
    return dict(**result,accepted_newton=sum(int(s["newton" if name=="managed" else "accepted_newton"]) for s in steps),
                peak_time_error=peak("error_estimate" if name=="managed" else "err_est"),
                signed_rad_erg=fsum(float(r["signed_erg"]) for r in rad),
                max_rad_fraction=max(float(r["relative"]) for r in rad),
                flux_work_erg=fsum(float(s["flux_work"]) for s in steps),
                change_erg=fsum(float(s["dE_tot"]) for s in steps),
                src_net_erg=fsum(float(s["src_net"]) for s in steps))


def compare(root,trial,out):
    pin=root/"pin"
    diag,costs=history(pin)
    first,last=(int(float(r["step"])) for r in (diag[0],diag[-1]))
    pinned_provenance(root,pin/"prefix.sha256",range(first,last+1))
    ref=reference_window(pin,first,last,slice_clock=stamp(diag[0],"time"))
    steps,end=trajectory(root,trial,first,diag[0],ref)
    duration=float(time(diag[-1])-time(diag[0]))
    effort=[totals("managed",ref,pin/"radiation_budget.csv"),
            totals("trial",steps,trial/"radiation.csv")]
    check(all(r["duration_s"]==duration for r in effort),"Different physical durations")
    ends={"managed":checkpoint(root,last),"trial":end}
    _,_,initial=read(checkpoint(root,first),precise=True)
    bands,peaks=[],[]
    exchange(trial,len(steps),bands,peaks)
    out.mkdir()
    save(out/"profiles.csv",profiles(*ends.values()))
    save(out/"lw.csv",(row for name,path,log in (("managed",None,ref),("trial",trial,steps))
        for row in lw_history(root,name,log,path,start=checkpoint(root,first))))
    save(out/"rates.csv",rates(root,initial,ends,duration))
    save(out/"effort.csv",effort)
    save(out/"trial.csv",[dict(**work("trial",trial,steps),
        cap_count=sum(float(s["cap_s"])<float(s["proposal_s"]) for s in steps),
        next_s=steps[-1]["next_s"])])
    save(out/"bands.csv",bands)
    save(out/"local.csv",peaks)
    save(out/"control.csv",(dict(step=c["step"],accepted=c["accepted"],
         other_gmres=int(c["gmres"])-c["accepted"],wall_s=c["wall_s"]) for c in costs))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this verification")
    compare(*map(Path,sys.argv[1:]))
