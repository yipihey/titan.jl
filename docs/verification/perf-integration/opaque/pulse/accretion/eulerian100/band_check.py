"""Check the z19 pressure fit and report changes on common parent faces."""
import json
import math
from pathlib import Path
import re
import sys

from profiles import checkpoint


def fit(log):
    matches = re.findall(r"fit = \(n = (\d+), fraction = ([\d.eE+-]+), iteration = \d+\)", log)
    if len(matches) != 1:
        raise ValueError("expected one initial support fit")
    n, f = matches[0]
    if not 0 < float(f) <= 1:
        raise ValueError("invalid support fraction")
    return int(n), float(f)


def verify(base, trial, first, last, join, trial_join):
    m, r, u, rho, T = base
    mass, radius, velocity, density, temp = trial
    count = last-first+1
    if not 1 < first <= last < join < len(r) or trial_join != join+count:
        raise ValueError("support join moved")
    for state, size in ((base, len(r)), (trial, len(r)+count)):
        for j, field in enumerate(state):
            if len(field) != size-int(j>=3) or not all(map(math.isfinite, field)):
                raise ValueError("invalid initial state")
            if j < 3 and field[0] != 0 or j >= 3 and min(field) <= 0:
                raise ValueError("invalid centre or thermodynamics")
            if j < 2 and any(b<=a for a,b in zip(field,field[1:])):
                raise ValueError("nonmonotone mesh or mass")
    faces = [i+min(count,max(0,i-first+1)) for i in range(len(r))]
    if [radius[j] for j in faces] != r:
        raise ValueError("parent radii changed")
    for i in range(first,last+1):
        mid = radius[faces[i]-1]
        expected = r[i]*math.sqrt(r[i-1]/r[i])
        # The Julia power and Python square root can round differently.
        if abs(mid-expected)>2*math.ulp(expected):
            raise ValueError("expected logarithmic bisection")
    if mass[trial_join:] != m[join:] or velocity[trial_join:] != u[join:]:
        raise ValueError("join or exterior flow changed")
    return dict(max_dm_fraction=max(abs(mass[j]/m[i]-1) for i,j in enumerate(faces) if i),
                max_du_cms=max(abs(velocity[j]-u[i]) for i,j in enumerate(faces)),
                central_density_ratio=density[0]/rho[0], central_T_ratio=temp[0]/T[0],
                tff_ratio=math.sqrt(rho[0]/density[0]), join_mass_g=m[join])


def check(base, trial, log, trial_log, first, last):
    for name in ("config.toml","boundary.toml"):
        if (base/name).read_bytes() != (trial/name).read_bytes():
            raise ValueError(f"different {name}")
    join, f = fit(log.read_text())
    other, g = fit(trial_log.read_text())
    if join != 192:
        raise ValueError("unexpected parent join")
    fields = ("m","r","u","rho","T")
    data = verify(checkpoint(base,0,209,fields)[1],
                  checkpoint(trial,0,209+last-first+1,fields)[1],first,last,join,other)
    return dict(data, parent_fraction=f, trial_fraction=g, trial_join=other)


if __name__ == "__main__":
    print(json.dumps(check(*map(Path,sys.argv[1:5]),*map(int,sys.argv[5:])),sort_keys=True))
