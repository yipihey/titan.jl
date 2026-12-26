"""Integrate saved face fluxes on the union of two accepted clock grids."""
from bisect import bisect_left
from math import fsum, pi
from pathlib import Path
import sys

from cloud_prefix import file_digest
from compare_cloud_states import read, checkpoint_config
from graded_crossing import write
from refinement_cost import remaining


def history(root, first, last, label, inputs):
    frames = []
    for step in range(first,last+1):
        path = root/"ck"/f"ck_{step:09d}.h5"
        raw, clock, state = read(path, precise=True, include_h2=False)
        cfg = checkpoint_config(raw)
        if step == first:
            config, grid, start = cfg, state["r"], clock
        if cfg != config or grid != state["r"]:
            raise ValueError("Changing grid or configuration")
        t = remaining(start,clock)
        if frames and t <= frames[-1][0]:
            raise ValueError("Non-increasing clock")
        inputs.append(dict(label=label,step=step,elapsed=t,sha256=file_digest(path)))
        frames.append((t,state["F_1"],state["F_2"]))
    return config,grid,start,clock,frames


def interpolate(times, values, t):
    i = bisect_left(times,t)
    if times[i] == t:
        return values[i]
    f = (t-times[i-1])/(times[i]-times[i-1])
    return (1-f)*values[i-1]+f*values[i]


def integral(ts, y, absolute=False):
    # Split a sign-changing linear segment into two triangles for the L1 norm.
    def mean(a,b):
        if not absolute:
            return (a+b)/2
        if (a < 0 < b) or (b < 0 < a):
            return (a*a+b*b)/(2*(abs(a)+abs(b)))
        return (abs(a)+abs(b))/2
    return fsum((t-s)*mean(a,b) for s,t,a,b in zip(ts,ts[1:],y,y[1:]))


def compare(ref, other, label):
    cfg,r,start,end,frames = ref
    c,g,s,e,alt = other
    if (r,start,end,frames[0]) != (g,s,e,alt[0]):
        raise ValueError("Different grid, clock interval or initial flux")
    expected = {**cfg,"solver":dict(cfg["solver"])}
    if label == "trial":
        expected["solver"]["chemistry_rtol_factor"] = 4.
    elif label == "tight":
        expected["solver"]["dterr_rtol"] /= 4
    else:
        raise ValueError(label)
    if c != expected:
        raise ValueError("Unexpected configuration")
    a,b = ([row[0] for row in x] for x in (frames,alt))
    ts = sorted(set(a+b))
    for group in (1,2):
        for j,radius in enumerate(r):
            if radius == 0:
                continue
            x,y = ([row[group][j] for row in h] for h in (frames,alt))
            diff = [interpolate(b,y,t)-interpolate(a,x,t) for t in ts]
            norm = integral(a,x,True)
            signed = integral(ts,diff)
            l1 = integral(ts,diff,True)
            area = 4*pi*radius**2
            yield dict(label=label,group=group,face=j+1,r_cm=radius,
                       reference_erg=area*integral(a,x),absolute_reference_erg=area*norm,
                       delta_erg=area*signed,l1_erg=area*l1,
                       signed_fraction=signed/norm if norm else None,
                       l1_fraction=l1/norm if norm else None,
                       endpoint_delta=y[-1]-x[-1],peak_absolute_delta=max(map(abs,diff)))


def main(control, trial, tight, out):
    inputs = []
    ref = history(control,954,1092,"control",inputs)
    rows = []
    for label,root,last in (("trial",trial,1053),("tight",tight,1224)):
        rows.extend(compare(ref,history(root,954,last,label,inputs),label))
    out.mkdir()
    write(out/"inputs.csv",inputs)
    write(out/"faces.csv",rows)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
