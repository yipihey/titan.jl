"""Compare direct ray deposition with the shell-mean absorption response."""
import csv
from math import fsum, isclose
from pathlib import Path
import sys

from beam_absorption import trace
from retarded import RadialHistory
from retarded_pulse import inputs
from vacuum import C, LSUN, advance, times


def evolve(grid,initial,clock,inlet,rates,forcing,sub):
    def power(i):
        return [inlet[i],*forcing[i]]
    last_loss = [k[0]*e for k,e in zip(rates,initial,strict=True)]
    p = [inlet[0],*(q-loss for q,loss in zip(forcing[0],last_loss,strict=True))]
    history = RadialHistory(grid,initial,p)
    totals = [0.]*len(initial)
    stored = initial
    peak = 0.
    for i,t in enumerate(clock[1:],1):
        for j in range(1,sub+1):
            def interpolate(a,b):
                return b if j==sub else a+(b-a)*j/sub
            end = interpolate(clock[i-1],t)
            dt = end-history.t
            old = history.powers
            forcing_end = list(map(interpolate,power(i-1),power(i)))
            coeff = [interpolate(k[i-1],k[i]) for k in rates]
            new,faces = history.advance(end,forcing_end,faces=True,absorption=coeff)
            if min(*faces,*new)<0:
                raise ValueError("negative energy")
            for m in range(len(rates)):
                loss = coeff[m]*new[m]
                if not isclose(history.powers[m+1],forcing_end[m+1]-loss,
                               abs_tol=1e-15*max(abs(forcing_end[m+1]),abs(loss)),rel_tol=1e-12):
                    raise ValueError("inconsistent endpoint")
                totals[m] += dt*(last_loss[m]+loss)/2
                last_loss[m] = loss
                net = dt*(old[m+1]+history.powers[m+1])/2
                residual = fsum([new[m],-stored[m],faces[m+1],-faces[m],-net])
                peak = max(peak,abs(residual)/initial[m])
            stored = new
    return totals,peak


def residence(grid,initial,clock,inlet,rates,mean_area):
    # No sources. The two paths differ only in volume / (area * c).
    tau = times([x*C for x in grid],mean_area)
    y = [e/t for e,t in zip(initial,tau,strict=True)]
    totals = [0.]*len(y)
    for j,(a,b) in enumerate(zip(clock,clock[1:])):
        z,_ = advance(y,tau,b-a,inlet[j],inlet[j+1])
        if min(z)<0:
            raise ValueError("negative beam energy")
        for i,k in enumerate(rates):
            totals[i] += (b-a)*tau[i]*(y[i]*k[j]+z[i]*k[j+1])/2
        y = z
    return totals


def compare(parent):
    grid,initial,samples = inputs(parent)
    x = [r-grid[0] for r in grid]
    clock = [r[1] for r in samples]
    inlet = [r[2] for r in samples]
    states = [r[3] for r in samples]
    rates = [[C*r["rho"]*r["kap_E"] for r in zone] for zone in zip(*states,strict=True)]
    for row in states:
        for r in row:
            physical = C*r["rho"]*r["kap_E"]*r["volume"]*r["E"]/LSUN
            if not isclose(physical,r["absorption"],rel_tol=1e-12):
                raise ValueError("inconsistent archived absorption")
    blank = [[0.]*len(initial) for _ in clock]
    sources = [[fsum([r["emission"],r["lines"],-r["transport"]]) for r in row] for row in states]
    incident = fsum((b-a)*(u+v)/2 for a,b,u,v in zip(clock,clock[1:],inlet,inlet[1:]))
    available = fsum(initial)+incident
    beam = []
    balances = []
    for n in (1,2):
        heat,stored,escaped = trace(x,initial,clock,inlet,rates,n)
        beam.append(heat)
        balances.append(abs(fsum([*heat,*stored,escaped,-available]))/available)
    trials = [evolve(x,initial,clock,inlet,rates,q,n) for q,n in
              [(blank,1),(blank,2),(sources,1),(sources,2)]]
    # Hold the radiation field from the prescribed-source replay fixed,
    # then integrate what that field would deposit without feedback.
    def prescribed(boundary,row):
        return [boundary,*[fsum([r["continuum"],r["lines"],-r["transport"]]) for r in row]]
    fixed = RadialHistory(x,initial,prescribed(inlet[0],states[0]))
    storage = [initial]
    for time,boundary,row in zip(clock[1:],inlet[1:],states[1:],strict=True):
        stored,_ = fixed.advance(time,prescribed(boundary,row))
        storage.append(stored)
    outer,mean = [residence(grid,initial,clock,inlet,rates,flag) for flag in (False,True)]
    for i,k in enumerate(rates):
        archived = fsum((b-a)*(p[i]["absorption"]+q[i]["absorption"])/2
                         for a,b,p,q in zip(clock,clock[1:],states,states[1:]))
        passive = fsum((b-a)*(p[i]*u+q[i]*v)/2
                       for a,b,p,q,u,v in zip(clock,clock[1:],storage,storage[1:],k,k[1:]))
        r,s = grid[i:i+2]
        area_factor = 3/(1+r/s+(r/s)**2)
        yield dict(zone=163+i,area_factor=area_factor,max_tau_abs=max(k)*(x[i+1]-x[i]),
                   archived_erg=archived*LSUN,passive_erg=passive*LSUN,
                   outer_erg=outer[i]*LSUN,mean_erg=mean[i]*LSUN,
                   beam_erg=beam[1][i]*LSUN,quadrature_change=beam[0][i]/beam[1][i]-1,
                   implicit_beam_erg=trials[0][0][i]*LSUN,half_beam_erg=trials[1][0][i]*LSUN,
                   implicit_all_erg=trials[2][0][i]*LSUN,half_all_erg=trials[3][0][i]*LSUN,
                   max_balance=max(t[1] for t in trials),beam_balance=max(balances))


if __name__=="__main__":
    records = list(compare(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
