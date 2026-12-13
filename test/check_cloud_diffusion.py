"""Check two cloud_eddy_diffusion.jl replays against the archived pilot.

python3 -B test/check_cloud_diffusion.py ACOUSTIC_DIR BASE_DIR TRIAL_DIR RUN
"""
import csv
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from compare_cloud_states import checkpoint_config, read, shell_volume


def rows(path):
    data = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            # The pilot records no positive steady solution for S ≤ 0.
            values = {k: float(v) for k, v in row.items()
                      if k not in ("local_w","local_flux")}
            key = values["step"], values.get("zone")
            if key in data or not all(map(math.isfinite,values.values())):
                raise ValueError(f"Repeated or invalid sample in {path} at {key}")
            data[key] = values
    return data


def check_fluxes(run, new, balance, tol):
    # Independent evaluation of the harmonic diffusivity and the
    # gradient of w². Extra precision avoids subtracting rounded squares.
    largest = 0.
    for i in range(310,378):
        cfg,time,state = read(run/"ck"/f"ck_{i:09d}.h5")
        alpha = checkpoint_config(cfg)["convection"]["alpha_t"]
        r,rho,w = (state[name] for name in ("r","rho","w"))
        if alpha != 1 or w[0] != 0 or min(w[:7]) < 0:
            raise ValueError("Unexpected pilot transport or centre")
        for j in range(1,7):
            a = new[i,j]
            mass = sum(rho[k]*shell_volume(r[k],r[k+1]) for k in (j-1,j))/2
            if time != a["time_s"] or w[j] != a["w"] or abs(mass/a["dual_g"]-1) > tol:
                raise ValueError(f"Checkpoint mismatch at {(i,j)}")
            if j > 1 and new[i,j-1]["outward_edge"] != a["inward_edge"]:
                raise ValueError(f"Unshared power at {(i,j)}")
            with localcontext() as ctx:
                ctx.prec = 60
                lo,hi = map(Decimal,w[j-1:j+1])
                inner,outer = map(Decimal,r[j-1:j+1])
                area = Decimal(math.pi)*(inner+outer)**2
                ell = (Decimal(balance[i,max(1,j-1)]["ell"])+Decimal(balance[i,j]["ell"]))/2
                speed = 2/(1/lo+1/hi) if min(lo,hi)>0 else Decimal(0)
                power = -area*Decimal(rho[j-1])*ell*speed*(hi**2-lo**2)/(outer-inner)
            if not math.isclose(float(power),a["inward_edge"],rel_tol=tol):
                raise ValueError(f"Diffusion power mismatch at {(i,j)}")
            if power:
                largest = max(largest,abs(a["inward_edge"]/float(power)-1))
    print("Largest harmonic flux relative difference",largest)


def check(pilot, base, trial, run):
    pilot = pilot.resolve()
    balance = rows(pilot/"balance.csv")
    saved = rows(pilot.parent/"face"/"parcels.csv")
    old, new = (rows(d/"diffusion.csv") for d in (base,trial))
    expected = {(i,j) for i in range(310,378) for j in range(1,7)}
    if not old.keys() == new.keys() == balance.keys() == expected:
        raise ValueError("Missing pilot faces")
    # 2mw dw/dt and the two fluxes have different multiplication
    # orders. Compare against their gross power to allow cancellation.
    tol = 16*sys.float_info.epsilon
    changes = 0
    for key,b in balance.items():
        a,t = old[key],new[key]
        for x in (a,t):
            if (x["time_s"],x["w"],x["flux"]) != (b["time_s"],b["speed"],b["flux"]):
                raise ValueError(f"Background changed at {key}")
        if a["dual_g"] != t["dual_g"] or t["dual_g"] <= 0:
            raise ValueError(f"Dual mass changed at {key}")
        if key in saved:
            ref = saved[key]
            # The archived calculation subtracted advection from the
            # combined spatial derivative. Here its input flux is zero.
            if abs(a["diffusion"]-ref["diffusion"]) > tol*(abs(ref["adv"])+abs(ref["diffusion"])):
                raise ValueError(f"Original diffusion disagrees at {key}")
        power = 2*t["dual_g"]*t["w"]*t["diffusion"]
        terms = power,t["outward_edge"],-t["inward_edge"]
        if abs(math.fsum(terms)) > tol*math.fsum(map(abs,terms)):
            raise ValueError(f"Unbalanced turbulent diffusion at {key}")
        changes += a["diffusion"]*t["diffusion"] < 0
    print(len(expected),"faces checked, changes of direction",changes)
    check_fluxes(run,new,balance,tol)
    for d in (base,trial):
        totals = rows(d/"totals.csv")
        if totals.keys() != {(i,None) for i in range(310,378)}:
            raise ValueError("Missing domain totals")
        defects = []
        for (step,_),x in totals.items():
            if x["time_s"] != balance[step,1]["time_s"] or x["gross_power"] <= 0:
                raise ValueError(f"Invalid domain sample at {step}")
            defects.append(x["absolute_gap"]/x["gross_power"])
        print(d,"absolute gap / gross power",min(defects),max(defects))
        if d == trial and max(defects) > tol:
            raise ValueError("Domain diffusion mismatch")


if __name__ == "__main__":
    check(*map(Path,sys.argv[1:]))
