"""Check conservative interval outputs and isolate optical inlet sampling errors."""
import csv
from math import fsum, pi
from pathlib import Path
import sys

from optical_transit import C, LSUN, trajectories
from remap import delayed
from retarded import RadialHistory


def measure(grid,initial,rows,control):
    travel = grid[-1]-grid[0]
    def powers(row):
        return [row["L162"]]+[0.]*len(initial)
    history = RadialHistory(grid,initial,powers(rows[0]))
    balance,exact,delta,amounts = [],[],[],[]
    peak_error = 0.
    storage = initial
    peak = 0
    for row in rows[1:]:
        a,b = history.t,row["seconds"]
        p = powers(row)
        entering = (b-a)*(history.powers[0]+p[0])/2
        new,out = history.advance(b,p)
        peak = max(peak,len(history.records))
        if min(*new,out)<0:
            raise ValueError("negative energy")
        balance.append(fsum([*new,out,-entering,*(-v for v in storage)])/fsum(initial))
        storage = new
        if a<travel:
            continue
        own = delayed(rows,a-travel,b-travel)
        ref = delayed(control,a-travel,b-travel)
        exact.append(abs(own-out)/(b-a))
        peak_error = max(peak_error,abs(out-ref)/(b-a))
        delta.append(out-ref)
        amounts.append(ref)
    return dict(steps=len(balance),max_records=peak,max_step_residual=max(map(abs,balance)),
                cumulative_residual=fsum(balance),post_transit=len(exact),
                vacuum_max_error_Lsun=max(exact),
                max_mean_error_Lsun=peak_error,
                signed_fraction=fsum(delta)/fsum(amounts),
                unsigned_fraction=fsum(map(abs,delta))/fsum(amounts))


def check(parent):
    for label,s,rows,control in trajectories(parent):
        r = s["r"][162:170]
        initial = [4*pi/3*(b**3-a**3)*e/LSUN for a,b,e in
                   zip(r[:-1],r[1:],s["E_2"][162:169],strict=True)]
        yield dict(label=label,**measure([x/C for x in r],initial,rows,control))


if __name__=="__main__":
    records = list(check(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
