"""Check accepted IR moments, rays and binary explorer samples through a retry sequence."""
import csv
from decimal import localcontext
import math
from pathlib import Path
import struct
import sys

from check_radiation_trace import rows
from cloud_prefix import pinned_provenance
from cloud_ray_balance import ray_grid, history, energy_pairs
from compare_cloud_states import read
from force_window import saved_frames

C = 2.99792458e10  # cm/s


def same_f32(x, sample):
    if struct.pack("<f", x) != struct.pack("<f", sample):
        raise ValueError(f"Explorer mismatch {x} vs {sample}")


def audit(root, prefix, first, last, zone):
    def ck(i):
        return root/"ck"/f"ck_{i:09d}.h5"

    pin = prefix/"prefix.sha256"
    steps = [0, *range(first,last+1)]
    pinned_provenance(root,pin,steps)
    config, r, bath, shells = ray_grid(ck(0))
    k = zone-1
    if not 0 < k < len(shells)-1:
        raise ValueError("Expected an interior shell")
    solver = {int(s["step"]): s for s in rows(prefix/"solver.csv")}
    for i, time, f in saved_frames(root,first,last,precise=True):
        cfg, clock, s = read(ck(i),precise=True)
        if cfg!=config or time!=clock or r!=s["r"]:
            raise ValueError("Mismatched grid, configuration or clock")
        e, flux = s["E_1"], s["F_1"]
        h = history(ck(i),len(shells))
        low, pairs = energy_pairs(bath,shells,h,e,s["ir_lo"])
        E, J = pairs[k]
        floor = min(bath+h[d][j]+h[d+2][j] for d in (0,1) for j,_ in shells[k])
        for j in range(k-1,k+2):
            same_f32(math.log10(e[j]),f["logE_1"][j])
        for j in (k,k+1):
            a = math.log10(abs(flux[j])/C)
            same_f32(a,f["logFc_1"][j-1])
            same_f32(a-math.log10(max(e[j-1:j+1])),f["logFratio_1"][j-1])
        depth = [s["rho"][j]*10**f["logkap_1"][j]*(r[j+1]-r[j]) for j in range(k-1,k+2)]
        yield dict(step=i,dt_s=solver[i]["dt_s"],retries=solver[i]["rejected_newton"],
                   zone=zone,T_K=s["T"][k],rho=s["rho"][k],inner_E=e[k-1],E=float(E),
                   outer_E=e[k+1],J=float(J),gap=float((E-J)/E),min_I_over_J=float(floor/J),
                   global_min_I=float(low),tau_inner=sum(depth[:2])/2,tau_outer=sum(depth[1:])/2,
                   inner_F_cE=flux[k]/C/e[k],outer_F_cE=flux[k+1]/C/e[k],
                   outer_F_cEmax=flux[k+1]/C/max(e[k:k+2]))
    pinned_provenance(root,pin,steps)


if __name__=="__main__":
    root,prefix,first,last,zone = sys.argv[1:]
    with localcontext() as ctx:
        ctx.prec = 80  # Match cloud_ray_balance for the disk volume differences.
        for i,row in enumerate(audit(Path(root),Path(prefix),int(first),int(last),int(zone))):
            if i==0:
                writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
