"""Compare the Run 98 retries with radiation and gas storage enabled separately."""
from fractions import Fraction
from math import fsum, pi
from pathlib import Path
import sys
import tomllib

from check_compensated_exchange import interval, check_control, radiation
from check_growth_window import trajectory
from check_hot_ledger import density_change
from check_hot_proposal import targets
from check_thermal_grid import profiles, lw_history
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, verify_same_start
from compare_projection_window import records, save, summary
from refinement_cost import stamp


def report(root,run,out):
    work,compared,doses,budgets = [],[],[],[]
    bc = tomllib.loads((root/"boundary.toml").read_text())
    check(bc["u_outer"]<0 and bc["outer_kind"]=="inflow","Unexpected exterior")
    for n in (855,858):
        case = run/str(n)
        prev,original,dt = interval(root,(852,860,n))
        starts = dict(control=checkpoint(root,n),exchange=case/"exchange"/"initial.h5",
                      storage=case/"storage"/"initial.h5")
        verify_same_start(starts["control"],starts["exchange"],compensated_exchange=True)
        verify_same_start(starts["exchange"],starts["storage"],compensated_density=True)
        _,_,a = read(starts["control"],precise=True)
        incoming = Fraction(-4*pi*a["r"][-1]**2*bc["u_outer"]*bc["rho_outer"])*Fraction(dt)
        ends = {}
        for mode,start in starts.items():
            for parts in ((2,) if mode=="control" else (1,2)):
                name = mode if mode=="control" else mode+str(parts)
                folder = case/mode if mode=="control" else case/mode/str(parts)
                grid = targets(stamp(prev,"time"),dt,parts)
                steps,end = trajectory(root,folder,n,prev,original,anchor=start,targets=grid)
                if mode=="control":
                    check_control(root,folder,steps,original)
                ends[name] = end
                stats = summary(name,steps)
                check(stats["duration_s"]==dt,"Wrong interval")
                _,_,b = read(end,precise=True)
                timing = list(records(folder/"cost.csv"))
                check(len(timing)==len(steps),"Missing timing")
                work.append(dict(anchor=n,**stats,requested=parts,
                                 thermal_trials=sum(int(r["thermal_trials"]) for r in steps),
                                 thermal_accepted=sum(int(r["thermal_accepted"]) for r in steps),
                                 compile_s=fsum(float(r["compile_s"]) for r in timing),
                                 inflow_g=float(incoming),mass_gap_g=float(density_change(a,b)-incoming)))
                budgets.extend(dict(anchor=n,mode=mode,**r) for r in radiation(steps,folder))
                doses.extend(dict(anchor=n,**r) for r in lw_history(root,name,steps,folder,start=start))
        for left,right in (("control","exchange2"),("control","exchange1"),
                           ("exchange1","storage1"),("exchange2","storage2"),
                           ("exchange1","exchange2"),("storage1","storage2")):
            compared.extend(dict(anchor=n,left=left,right=right,**r) for r in profiles(
                ends[left],ends[right],compensated_exchange=left=="control",
                compensated_density=left.startswith("exchange") and right.startswith("storage")))
    out.mkdir()
    for name,table in (("retry",work),("endpoints",compared),("exposure",doses),("continuum",budgets)):
        save(out/(name+".csv"),table)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checkpoint assertions")
    report(*map(Path,sys.argv[1:]))
