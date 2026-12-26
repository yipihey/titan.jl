"""Audit dense cloud frames against checkpoint geometry and both parts of the clock."""
import argparse
import csv
from math import fsum, isfinite, log, pi, sqrt
from pathlib import Path

from audit_inner_density import M_H
from cloud_centre import L_SUN
from cloud_prefix import history
from compare_cloud_forces import snapshot
from compare_cloud_states import shell_volume
from force_window import G


def loss_metrics(loss, volumes, escaped):
    powers = [q*v for q,v in zip(loss, volumes, strict=True)]
    if not all(map(isfinite, [escaped,*powers])):
        raise ValueError("Missing line data")
    cooling = fsum(max(p,0) for p in powers)
    gas = fsum(powers)
    scale = max(abs(escaped),abs(gas))
    return dict(gas_loss=gas, escaped=escaped, positive=cooling,
                peak_shell=1+powers.index(max(powers)) if cooling else None,
                peak_share=max(powers)/cooling if cooling else None,
                relative_gap=abs(gas-escaped)/scale if scale else None)


def rows(root,first,last):
    if not 1 <= first <= last:
        raise ValueError("Need an accepted interval")
    _,steps = history(root/"solver.csv", ((i,None) for i in range(1,last+1)))
    prev = snapshot(root,first-1)
    for k in range(first,last+1):
        cur = snapshot(root,k)
        s,f = cur.state,cur.frame
        r = s["r"]
        if r[0] or s["u"][0] or cur.config != prev.config:
            raise ValueError(f"Invalid origin or changed configuration at {k}")
        dt = fsum((cur.time,-prev.time,cur.time_lo,-prev.time_lo))
        if dt <= 0 or dt != float(steps[k-1]["dt_s"]):
            raise ValueError(f"Clock mismatch at {k}")
        rho = s["rho"][0]
        tff = sqrt(3*pi/(32*G*rho))
        change = log(rho/prev.state["rho"][0])
        volumes = [shell_volume(a,b) for a,b in zip(r,r[1:])]
        line = loss_metrics(f["h2_line_net"],volumes,f["h2_L"][-1]*L_SUN)
        returned = fsum(q*v for q,v in zip(f["h2_absorbed"],volumes,strict=True))
        if not isfinite(returned):
            raise ValueError("Missing continuum return")
        yield dict(step=k, dt_s=dt, nH_ref=rho*cur.config["microphysics"]["x_primordial"]/M_H,
                   T_c=s["T"][0], T1_minus_T2=s["T"][0]-s["T"][1],
                   rho1_over_rho2=rho/s["rho"][1], xH2=s["x_chem_2"][0],
                   tff_s=tff, dlnrho_per_tff=change*tff/dt, returned=returned, **line)
        prev = cur


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("first",type=int)
    p.add_argument("last",type=int)
    p.add_argument("out",type=Path)
    args = p.parse_args()
    data = list(rows(args.root,args.first,args.last))
    with args.out.open("x",newline="") as out:
        writer = csv.DictWriter(out,fieldnames=data[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
