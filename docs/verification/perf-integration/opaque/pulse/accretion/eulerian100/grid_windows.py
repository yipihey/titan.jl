"""Audit work, pressure support and accepted durations on the three z19 cloud grids."""
import csv
from math import fsum, isclose, pi, sqrt
from pathlib import Path
import sys
import tomllib

from allocation_windows import summarize, validated_samples
from cloud_prefix import file_digest, history, valid_advance
from force_window import G, frames_for_steps, measure
from graded_throughput import check_closure

from collapse import central

# Common unpaused steps after crossing 1, 3.5 and 3.71 initial free-fall times.
WINDOWS = ((101,133), (176,189), (195,205))


def clock(r):
    return float(r["time_s"]), float(r["time_lo_s"])


def timing(ledger, first, last, tff):
    start = clock(ledger[first-2])
    previous = start
    for i in range(first,last+1):
        r = ledger[i-1]
        if (int(r["step"])!=i or r["mode"]!="trbdf2"
                or not valid_advance(previous,clock(r),float(r["dt_s"]))):
            raise ValueError(f"inconsistent solver clock at step {i}")
        previous = clock(r)
    return dict(start_tff=fsum(start)/tff,end_tff=fsum(previous)/tff)


def report(root, log, windows=WINDOWS):
    samples = validated_samples(root, log)
    stop = windows[-1][1]
    _,ledger = history(root/"solver.csv",((i,None) for i in range(1,stop+1)))
    _,stages = history(root/"h2_stages.csv",((i,s) for i in range(1,stop+1)
                                            for s in ("midpoint","endpoint")))
    tol = tomllib.loads((root/"config.toml").read_text())["solver"]["h2_coupling_tol"]
    tff = sqrt(3*pi/(32*G*central(root,0)[0]))
    for first,last in windows:
        work = summarize(samples,first,last)
        ages = timing(ledger,first,last,tff)
        closure = check_closure(stages[2*(first-1):2*last],tol)
        fields,perf = next(frames_for_steps(root,last,last))
        force = measure(fields,perf,0.5)
        rho,temp,x = central(root,last)
        # Export prints central quantities to eight significant digits.
        if (clock(ledger[last-1])!=(float(perf["t_s"]),float(perf["time_lo_s"]))
                or not isclose(float(perf["rho_c"]),rho,rel_tol=5e-8)
                or not isclose(float(perf["T_c"]),temp,rel_tol=5e-8)):
            raise ValueError("different solver, Explorer or checkpoint endpoint")
        yield dict(grid=log.stem,nz=len(fields["logrho"]),**work,**ages,
                   max_h2_closure=closure,rho_c=rho,T_c=temp,xH2_c=x,
                   **{k:force[k] for k in ("core_shells","outer_mass_solar","pressure",
                       "advection","viscosity","radiation","net","closure")},
                   sha256=file_digest(root/"ck"/f"ck_{last:09d}.h5"))


if __name__=="__main__":
    logs,*roots = map(Path,sys.argv[1:])
    out = None
    for name,root in zip(("z209","graded209","z233"),roots,strict=True):
        for record in report(root,logs/(name+".csv")):
            if out is None:
                out = csv.DictWriter(sys.stdout,fieldnames=record,lineterminator="\n")
                out.writeheader()
            out.writerow(record)
