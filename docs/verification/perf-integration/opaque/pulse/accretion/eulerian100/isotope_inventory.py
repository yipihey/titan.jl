"""Audit stored nuclear inventories without renormalizing the solution."""
import csv
import math
from pathlib import Path
import sys
from subprocess import run

from profiles import checkpoint, MSUN

# Composition.jl network order, including Fe54 after Ni56 and the free neutron.
A = (1,2,3,4,12,14,16,20,24,28,32,36,40,44,48,52,56,54,1)


def inventory(m,T,Y,initial):
    n = len(T)
    if (not n or len(initial)!=len(A) or len(m)!=n+1 or m[0]!=0 or len(Y)!=n*len(A)
            or not all(math.isfinite(v) for v in (*m,*T,*Y)) or min(Y)<0
            or min(T)<=0 or any(b<=a for a,b in zip(m,m[1:]))):
        raise ValueError("invalid nuclear checkpoint")
    dm = [(b-a)/MSUN for a,b in zip(m,m[1:])]
    cells = [Y[i:i+len(A)] for i in range(0,len(Y),len(A))]
    # Include the -1 in fsum to retain small signed residuals.
    err = [math.fsum([-1.,*(a*y for a,y in zip(A,cell))]) for cell in cells]
    k = max(range(n),key=lambda i: abs(err[i]))
    def total(q):
        return math.fsum(d*x for d,x in zip(dm,q,strict=True))
    def deficit(j):
        return total(A[j]*(initial[j]-y[j]) for y in cells)
    return (k+1,m[k]/MSUN,m[k+1]/MSUN,T[k],err[k],err[0],
            total(err),total(map(abs,err)),deficit(0),deficit(1),-deficit(3),
            initial[0]-cells[0][0],initial[0]-cells[k][0],initial[1]-cells[k][1],
            cells[k][2]-initial[2],cells[k][3]-initial[3],-deficit(2),2*initial[1])


def series(root,nz,last,parent=None):
    source = parent or root
    if parent:
        for group in ("/state","/controller","/meta"):
            run(["h5diff","-q",parent/"ck/ck_000000681.h5",root/"ck/ck_000000681.h5",
                 group,group],check=True)
    _,(y,) = checkpoint(source,0,nz,("Y_nuc",))
    initial = y[:len(A)]
    if len(y)!=nz*len(A) or y!=initial*nz:
        raise ValueError("expected homogeneous starting abundances")
    for step in sorted(set(range(0,last+1,25))|{last}):
        path = source if step<=681 else root
        _,values = checkpoint(path,step,nz,("m","T","Y_nuc"))
        if len(values[1])!=nz:
            raise ValueError("changed grid size")
        yield nz,step,*inventory(*values,initial)


if __name__=="__main__":
    coarse,parent,continuation = map(Path,sys.argv[1:4])
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("nz step worst_zone inner_Msun outer_Msun T_K worst_error central_error signed_Msun absolute_Msun H1_deficit_Msun D_deficit_Msun He4_gain_Msun central_H1_deficit worst_dYp_loss worst_dYd_loss worst_dY3_gain worst_dY4_gain He3_gain_Msun initial_Xd".split())
    for track in (series(coarse,100,4275),series(continuation,209,7190,parent)):
        samples = list(track)
        # Keep extrema and their neighbours. The full scan is available
        # for plotting without committing hundreds of similar rows.
        selected = {0,len(samples)-1}
        for j in (6,7,8,9):
            peak = max(range(len(samples)),key=lambda i:abs(samples[i][j]))
            selected.update((peak-1,peak,peak+1))
        for i,row in enumerate(samples):
            if i in selected or "--all" in sys.argv:
                writer.writerow([f"{x:.10g}" for x in row])
