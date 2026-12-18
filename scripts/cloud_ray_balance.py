"""Check the scalar and directional IR energy in a fixed-grid cloud.

python3 -B scripts/cloud_ray_balance.py RUN PREFIX_DIR > rays.csv
Add --zone K to follow one shell. Use --refine STEP and --replay DIR
to compare the starting state and the matched refine_cloud_step endpoints.
The history starts at step zero with an isotropic bath. Requires h5dump.
Read both words of the angular and scalar storage. Integrate annular
volumes directly from cylinder intersections, independently of TimeRays.
"""
import argparse
import csv
from decimal import Decimal, localcontext
from itertools import pairwise
from pathlib import Path
import re
import subprocess
import sys

from cloud_prefix import pinned_provenance, recorded_span
from compare_cloud_states import checkpoint_config, read


def weights(radii):
    """For each shell return (history index, half-volume fraction) pairs."""
    r = list(map(Decimal, radii))
    if not r or r[0] or len(r)<2 or any(a>=b for a,b in pairwise(r)):
        raise ValueError("Need increasing radii from zero")

    # Volume outside a cylinder of impact b in a sphere of radius R,
    # in units of 4π/3. The cylinder may completely enclose the sphere.
    def outside(R,b):
        if b>=R:
            return Decimal(0)
        x = R*R-b*b
        return x*x.sqrt()

    shells = [[] for _ in r[1:]]
    index = 0
    for j,(a,b) in enumerate(pairwise(r)):
        for k in range(j,len(shells)):
            u,v = r[k:k+2]
            part = (outside(v,a)-outside(v,b))-(outside(u,a)-outside(u,b))
            w = part/(2*(v**3-u**3))
            if not w>0:
                raise ValueError("Unresolved cylinder volume")
            shells[k].append((index,w))
            index += 1
    return shells


def history(path,n,*,segments=None):
    dump = subprocess.check_output(["h5dump","-y","-m","%.17g","-d","/state/ir_history",path],
                                  text=True)
    shape, = re.findall(r"DATASPACE  SIMPLE \{ \( ([0-9, ]+) \)",dump)
    block, = re.findall(r"DATA \{\n(.*?)\n\s*\}",dump,re.S)
    size = n*(n+1)//2 if segments is None else segments
    if tuple(map(int,shape.split(","))) != (4,size):
        raise ValueError("Expected two directions and two low parts")
    # Round-trip the binary64 values before doing decimal arithmetic.
    data = [Decimal(float(x)) for x in block.split(",")]
    if len(data)!=4*size or any(not x.is_finite() for x in data):
        raise ValueError("Invalid IR history")
    return [data[i:i+size] for i in range(0,len(data),size)]


def energy_pairs(bath,shells,columns,E,lo):
    """Return minimum directional energy and (scalar, angular) shell means."""
    inward,outward,in_lo,out_lo = columns
    low = min(bath+h+t for h,t in zip(inward+outward,in_lo+out_lo,strict=True))
    if low<0:
        raise ValueError("Negative total directional energy")
    pairs = []
    for shell,high,tail in zip(shells,E,lo,strict=True):
        stored = Decimal(high)+Decimal(tail)
        if not stored>0:
            raise ValueError("Nonpositive scalar IR energy")
        angular = bath+sum(w*(inward[i]+in_lo[i]+outward[i]+out_lo[i]) for i,w in shell)
        pairs.append((stored,angular))
    return low,pairs


def balance(bath,shells,columns,E,lo,zone=None):
    low,pairs = energy_pairs(bath,shells,columns,E,lo)
    gaps = [((s-a)/bath,(s-a)/s) for s,a in pairs]
    i = max(range(len(gaps)),key=lambda k:abs(gaps[k][0]))
    j = max(range(len(gaps)),key=lambda k:abs(gaps[k][1]))
    result = dict(centre_gap_B=float(gaps[0][0]),peak_zone=i+1,peak_gap_B=float(gaps[i][0]),
                  relative_zone=j+1,relative_gap=float(gaps[j][1]),min_I_B=float(low/bath))
    if zone is not None:
        if not 1<=zone<=len(E):
            raise ValueError("Invalid shell")
        k = zone-1
        excess = (Decimal(E[k])-bath+Decimal(lo[k]))/bath
        result.update(zone=zone,excess_B=float(excess),gap_B=float(gaps[k][0]))
    return result


def ray_grid(path):
    initial,t,s = read(path,precise=True)
    cfg = checkpoint_config(initial)
    radii = s["r"]
    if not (cfg["radiation"]["transient_ir"] and cfg["radiation"]["outer_bc"]=="cmb"
            and cfg["mesh"]["mode"]=="eulerian" and cfg["mesh"]["geometry"]=="spherical"
            and len(set(s["E_1"]))==1 and not any(s["ir_lo"])
            and not any(map(any,history(path,len(radii)-1))) and t==(0.,0.)):
        raise ValueError("Expected fixed spherical grid initially at the CMB")
    return initial,radii,Decimal(s["E_1"][0]),weights(radii)


def audit(root,prefix,zone=None,refine=None,replay=None):
    first,last = recorded_span(prefix,1)
    if first:
        raise ValueError("Need the initialized bath at step zero")
    if (refine is None)!=(replay is None) or refine is not None and not 1<=refine<=last:
        raise ValueError("Supply both a pinned step and a refinement directory")
    steps = range(last+1) if refine is None else sorted({0,refine-1,refine})
    pin = prefix/"prefix.sha256"
    pinned_provenance(root,pin,steps)
    def checkpoint(k):
        return root/"ck"/f"ck_{k:09d}.h5"
    initial,radii,bath,shells = ray_grid(checkpoint(0))

    def sample(path,step):
        config,clock,state = read(path,precise=True)
        if config!=initial or state["r"]!=radii:
            raise ValueError("Changed grid or configuration")
        columns = history(path,len(shells))
        return dict(step=step,time_s=clock[0],time_lo_s=clock[1],
                    **balance(bath,shells,columns,state["E_1"],state["ir_lo"],zone))

    if replay is None:
        for step in steps:
            yield sample(checkpoint(step),step)
    else:
        yield dict(bins=0,**sample(checkpoint(refine-1),refine-1))
        end = sample(checkpoint(refine),refine)
        with (replay/"resolution.csv").open() as file:
            bins = [int(row["bins"]) for row in csv.DictReader(file)]
        if not bins or bins[0]!=1 or bins!=sorted(set(bins)):
            raise ValueError("Expected increasing subdivisions starting at one")
        for n in bins:
            row = sample(replay/f"bins-{n}.h5",refine)
            if any(row[k]!=end[k] for k in ("time_s","time_lo_s")) or n==1 and row!=end:
                raise ValueError("Mismatched endpoint or failed control")
            yield dict(bins=n,**row)
    pinned_provenance(root,pin,steps)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("prefix",type=Path)
    parser.add_argument("--zone",type=int)
    parser.add_argument("--refine",type=int)
    parser.add_argument("--replay",type=Path)
    with localcontext() as ctx:
        # The disk spans over ten decades in radius. Cylinder subtraction
        # can lose twice that many decimal places before summing both words.
        ctx.prec = 80
        for i,row in enumerate(audit(**vars(parser.parse_args()))):
            if i==0:
                writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
