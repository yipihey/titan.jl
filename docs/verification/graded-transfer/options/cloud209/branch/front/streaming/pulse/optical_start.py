"""Verify isolated optical flux changes before comparing the first accepted states."""
from math import isfinite, pi, ulp
from pathlib import Path
import sys

from vacuum import C, LSUN, ledger, write


def profiles(folder):
    rows = ledger(folder/"faces.csv")
    if len(rows)%208 or len(rows) not in (208,416):
        raise ValueError("incomplete face history")
    for n in range(0,len(rows),208):
        block = [{k:float(v) for k,v in row.items()} for row in rows[n:n+208]]
        for i,row in enumerate(block,1):
            if (not all(map(isfinite,row.values())) or row["shell"]!=i or row["step"]!=3629+n//208
                    or row["r"] <= (block[i-2]["r"] if i>1 else 0)
                    or not 0<=row["wt"]<=1 or row["E"]<=0):
                raise ValueError("misaligned optical profile")
        yield block


def verify(original,patched):
    inner = 0.
    for a,b in zip(original,patched,strict=True):
        if any(a[k]!=b[k] for k in a if k!="row"):
            raise ValueError("different input state or angular factors")
        q = inner/a["r"]
        inner = a["r"]
        h = max(a["h"],0.)
        # Compare the change in the actual residual, not just the helper.
        beam = 4*pi*inner**2*C*a["E"]*h/LSUN
        scale = 1/(1+h*(3/(1+q+q*q)-1))
        expected = a["wt"]*beam*(1-scale)
        delta = b["row"]-a["row"]
        if abs(delta-expected)>64*ulp(max(abs(beam),abs(a["row"]),abs(b["row"]))):
            raise ValueError(f"unexpected optical forcing at shell {a['shell']}")
        yield dict(shell=int(a["shell"]),r_cm=inner,h=a["h"],weight=a["wt"],power=a["power"],
                   control=a["row"],trial=b["row"],delta=delta,predicted=expected)


def forcing(original,changes,dt):
    """Instantaneous shell heating shift from algebraic faces at fixed state."""
    if len(original)!=len(changes) or not isfinite(dt) or dt<=0:
        raise ValueError("invalid segment or step")
    for i in range(1,len(original)):
        left,right = original[i-1:i+1]
        if left["wt"]!=1 or right["wt"]!=1:
            continue
        # row = old face power minus constrained power for a fully tied face.
        # delta is therefore the decrease of outward power at fixed state.
        inner,outer = changes[i-1]["delta"],changes[i]["delta"]
        volume = 4*pi/3*(right["r"]**3-left["r"]**3)
        energy = right["E"]*volume
        rate = (outer-inner)*LSUN
        yield dict(shell=i+1,energy_erg=energy,inner_decrease=inner,outer_decrease=outer,
                   rate_erg_s=rate,fraction_per_s=rate/energy,linear_fraction=dt*rate/energy)


if __name__=="__main__":
    control,trial,out = map(Path,sys.argv[1:])
    initial = next(profiles(control))
    changes = list(verify(initial,next(profiles(trial))))
    # First archived Run 110 step duration, for comparison of scales only.
    rates = list(forcing(initial,changes,15443.57783939844))
    out.mkdir()
    write(out/"changes.csv",changes)
    write(out/"forcing.csv",rates)
