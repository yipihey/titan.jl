"""Vacuum limit of the group 2 thin flux row on the Run 110 outer grid."""
from math import fsum, pi, sqrt
from pathlib import Path
import sys

from compare import at, ledger, read, write

C = 2.99792458e10
LSUN = 3.828e33


def times(grid, geometry):
    """Stored energy per unit outward luminosity for a radial beam."""
    if len(grid)<2 or any(not 0<a<b for a,b in zip(grid,grid[1:])):
        raise ValueError("Expected a positive increasing radial segment")
    return [(b-a)/C * (1 if geometry else (1+a/b+(a/b)**2)/3)
            for a,b in zip(grid,grid[1:])]


def subdivide(grid,n):
    return [a+(b-a)*i/n for a,b in zip(grid,grid[1:]) for i in range(n)]+[grid[-1]]


def benchmark(grid):
    # For a unit impulse, each shell adds an exponential delay with
    # mean tau and variance tau^2. The vacuum solution is a pure delay.
    exact = (grid[-1]-grid[0])/C
    for n in (1,2,4,8,16,32):
        fine = subdivide(grid,n)
        for geometry in (False,True):
            tau = times(fine,geometry)
            yield dict(split=n,area="mean" if geometry else "outer",exact_s=exact,
                       centroid_s=fsum(tau),relative_bias=fsum(tau)/exact-1,
                       spread_s=sqrt(fsum(t*t for t in tau)))


def advance(y,tau,dt,left,right,*,slope=False):
    """TR-BDF2 for shell energy conservation with a time-linear inlet."""
    if not (dt>0 and len(y)==len(tau) and all(t>0 for t in tau)):
        raise ValueError("Invalid step")
    g = 2-sqrt(2)
    b = (1-g)**2/(g*(2-g))
    weights = [1.]+[t/(t+prev) for prev,t in zip(tau,tau[1:])] if slope else [0.]*len(tau)

    def stage(rhs,inlet):
        result = []
        for i,(v,t) in enumerate(zip(rhs,tau,strict=True)):
            p = g*dt/(2*t)
            # Linear extrapolation uses the upstream average or the
            # prescribed inlet located half a cell from the first centre.
            q = weights[i]
            prior = result[-1] if i else inlet
            v = (v+p*(inlet+q*prior))/(1+p*(1+q))
            inlet = v+q*(v-prior)
            result.append(v)
        return result,inlet

    rhs = []
    inlet = left
    for i,(v,t) in enumerate(zip(y,tau,strict=True)):
        q = weights[i]
        outlet = v+q*(v-(y[i-1] if i else left))
        rhs.append(v+g*dt/(2*t)*(inlet-outlet))
        inlet = outlet
    mid,_ = stage(rhs,left+g*(right-left))
    return stage([m+b*(m-v) for m,v in zip(mid,y)],right)


def drive(grid,state,rows):
    # Use the measured face-162 power as the only forcing. The same
    # initial shell energies are used for both constitutive relations.
    travel = (grid[-1]-grid[0])/C
    volumes = [4*pi*(b**3-a**3)/3 for a,b in zip(grid,grid[1:])]
    energy = [v*e/LSUN for v,e in zip(volumes,state,strict=True)]
    tau = [times(grid,flag) for flag in (False,True)]
    values = [[u/t for u,t in zip(energy,path)] for path in tau]
    for a,r in zip(rows,rows[1:]):
        dt = r["seconds"]-a["seconds"]
        values = [advance(y,t,dt,a["L162"],r["L162"])[0] for y,t in zip(values,tau)]
        if r["seconds"]>=travel:
            yield dict(step=r["step"],seconds=r["seconds"],observed=r["L169"],
                       outer=values[0][-1],mean=values[1][-1],
                       delayed=at(rows,r["seconds"]-travel,"L162"))


def refine(grid,rows,*,slope=False):
    # Start each discrete operator at steady state for the initial inlet.
    # Subtracting a constant would give the same experiment with zero data.
    travel = (grid[-1]-grid[0])/C
    exact = [at(rows,r["seconds"]-travel,"L162") for r in rows if r["seconds"]>=travel]
    for mesh in benchmark(grid):
        if slope and mesh["area"]!="mean":
            continue
        for sub in (1,4,8):
            tau = times(subdivide(grid,mesh["split"]),mesh["area"]=="mean")
            y = [rows[0]["L162"]]*len(tau)
            signal = []
            for a,r in zip(rows,rows[1:]):
                dt = (r["seconds"]-a["seconds"])/sub
                def inlet(i):
                    return a["L162"]+(r["L162"]-a["L162"])*i/sub
                for i in range(sub):
                    y,flux = advance(y,tau,dt,inlet(i),inlet(i+1),slope=slope)
                if r["seconds"]>=travel:
                    signal.append(flux)
            yield dict(split=mesh["split"],area=mesh["area"],substeps=sub,
                       max_error=max(abs(x-z) for x,z in zip(signal,exact,strict=True)),
                       peak=max(signal),exact_peak=max(exact),low=min(signal),exact_low=min(exact))


def main(root,curves,out,*,first=3629):
    _,_,s = read(root/"ck"/f"ck_{first:09d}.h5",precise=True,include_h2=False)
    rows = [dict(step=int(r["step"]),seconds=float(r["seconds"]),L162=float(r["L162"]),
                 L169=float(r["L169"])) for r in ledger(curves) if r["label"]=="reference"]
    if rows[0]["step"]!=first or rows[0]["seconds"]!=0:
        raise ValueError("Expected archived pulse interval")
    for j in (162,169):
        if rows[0][f"L{j}"]!=4*pi*s["r"][j]**2*s["F_2"][j]/LSUN:
            raise ValueError("Different starting state")
    grid = s["r"][162:170]
    write(out/"linear.csv",list(refine(grid,rows,slope=True)))
    write(out/"shape.csv",list(refine(grid,rows)))
    write(out/"vacuum.csv",list(benchmark(grid)))
    write(out/"driven.csv",list(drive(grid,s["E_2"][162:169],rows)))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
