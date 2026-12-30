"""Transport recorded Run 110 optical luminosities through fixed spherical shells."""
import csv
from math import fsum, isclose, pi
from pathlib import Path
import sys

from compare import file_digest, ledger, read
from exchange import group, OUTER
from refinement_cost import remaining
from remap import delayed
from retarded import RadialHistory
from vacuum import C, LSUN


def inputs(parent):
    here = Path(__file__).parent
    curves = [r for r in ledger(here/"curves.csv") if r["label"]=="reference"]
    data = group(here/"exchange/interval.csv")
    if [int(r["step"]) for r in curves]!=list(data):
        raise ValueError("incomplete optical history")
    ck = parent/"ck/ck_000003629.h5"
    if file_digest(ck)!=curves[0]["sha256"]:
        raise ValueError("wrong initial state")
    _,start,state = read(ck,precise=True,include_h2=False)
    radii = state["r"][162:170]
    grid = [r/C for r in radii]
    volumes = [4*pi/3*(b**3-a**3) for a,b in zip(radii,radii[1:])]
    initial = [v*e/LSUN for v,e in zip(volumes,state["E_2"][162:169],strict=True)]
    samples = []
    for row in curves:
        step = int(row["step"])
        shells = list(data[step].values())
        t = float(row["seconds"])
        if list(data[step])!=list(OUTER) or any(
                remaining(start,(r["time"],r["time_lo"]))!=t or r["outer_tie"]!=1 or
                not isclose(r["volume"],v,rel_tol=1e-14)
                for r,v in zip(shells,volumes,strict=True)):
            raise ValueError("incorrect clock, geometry or tie")
        if not (isclose(shells[0]["inner"],float(row["L162"]),rel_tol=1e-14) and
                isclose(shells[-1]["outer"],float(row["L169"]),rel_tol=1e-14)):
            raise ValueError("inconsistent face powers")
        power = float(row["L162"])
        samples.append((step,t,power,shells))
    return grid,initial,samples


def measure(parent):
    grid,initial,samples = inputs(parent)
    travel = grid[-1]-grid[0]
    inlet = []
    for i,(step,t,power,shells) in enumerate(samples):
        inlet.append(dict(seconds=t,L162=power))
        sources = [fsum([r["continuum"],r["lines"],-r["transport"]]) for r in shells]
        p = [power,*sources]
        beam = [power,*([0.]*len(sources))]
        if i==0:
            if t!=0:
                raise ValueError("initial clock")
            with_source = RadialHistory(grid,initial,p)
            vacuum = RadialHistory(grid,initial,beam)
            stored = initial
            continue
        a = with_source.t
        dt = t-a
        boundary = dt*(power+with_source.powers[0])/2
        injected = dt*fsum(sources+list(with_source.powers[1:]))/2
        generation = [dt*(x+y)/2 for x,y in zip(sources,with_source.powers[1:],strict=True)]
        new,faces = with_source.advance(t,p,faces=True)
        out = faces[-1]
        local = [fsum([end,-old,-lo,hi,-source])/scale for end,old,lo,hi,source,scale in
                 zip(new,stored,faces[:-1],faces[1:],generation,initial,strict=True)]
        empty,exit0 = vacuum.advance(t,beam)
        if min(*new,*empty,out,exit0)<0:
            raise ValueError("negative stored or escaped energy")
        residual = fsum([*new,out,-boundary,-injected,*(-e for e in stored)])
        analytic = delayed(inlet,a-travel,t-travel) if a>=travel else None
        yield dict(step=step,seconds=t,dt_s=dt,records=len(with_source.records),
                   input_erg=boundary*LSUN,source_erg=injected*LSUN,
                   stored_erg=fsum(new)*LSUN,escaped_erg=out*LSUN,
                   source_escape_erg=(out-exit0)*LSUN,
                   balance_over_initial=residual/fsum(initial),
                   max_shell_residual=max(map(abs,local)),mean_Lsun=out/dt,
                   vacuum_Lsun=exit0/dt,exact_Lsun=analytic/dt if analytic is not None else "")
        stored = new


if __name__=="__main__":
    records = list(measure(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
