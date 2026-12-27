"""Check the frozen group 2 residual against archived states and integrate the pulse."""
from collections import defaultdict
from math import fsum, isfinite, pi, ulp
from pathlib import Path
import sys

from budget import integrate, shell_volume
from compare import file_digest, ledger, read, write
from vacuum import LSUN

OUTER = range(163,170)
POWERS = ("emission","absorption","continuum","lines","gain","transport","rate")


def close(a,b,scale):
    # Account for rounding of the geometric products, a division and
    # summation. Subtractions can be much smaller than their operands.
    if abs(a-b)>16*ulp(scale):
        raise ValueError(f"Mismatch {a} vs {b}")


def group(path):
    data = defaultdict(dict)
    for r in ledger(path):
        step,k = int(r["step"]),int(r["zone"])
        values = {key:float(v) for key,v in r.items()}
        if k in data[step] or not all(map(isfinite,values.values())):
            raise ValueError("Invalid sample")
        data[step][k] = values
    return dict(data)


def check(rows,step,path,sha):
    if file_digest(path)!=sha:
        raise ValueError("Checkpoint changed")
    _,clock,s = read(path,precise=True,include_h2=False)
    for k,r in rows.items():
        if ((r["time"],r["time_lo"])!=clock or step!=r["step"] or
            (r["T"],r["rho"],r["E"])!=tuple(s[f][k-1] for f in ("T","rho","E_2"))):
            raise ValueError("Different state")
        a,b = s["r"][k-1:k+1]
        close(r["volume"],shell_volume(a,b),r["volume"])
        for j,key in ((k-1,"inner"),(k,"outer")):
            close(r[key],4*pi*s["r"][j]**2*s["F_2"][j]/LSUN,abs(r[key]))
        close(r["gain"],r["outer"]-r["inner"],abs(r["inner"])+abs(r["outer"]))
        close(r["continuum"],r["emission"]-r["absorption"],
              abs(r["emission"])+abs(r["absorption"]))
        if k in OUTER and r["outer_tie"]!=1:
            raise ValueError("Outer face outside fully thin branch")
        close(r["rate"],fsum([r["continuum"],r["lines"],-r["gain"],-r["transport"]]),
              fsum(abs(r[key]) for key in POWERS[2:]))


def summarize(root,reference,source):
    here = Path(__file__).parent
    def ck(step):
        return root/"ck"/f"ck_{step:09d}.h5"
    peaks = {int(r["step"]):int(r["shell"]) for r in ledger(here/"maxima.csv")}
    inputs = {int(r["step"]):r["sha256"] for r in ledger(source/"inputs.csv")}
    samples = group(source/"exchange.csv")
    if samples.keys()!=peaks.keys() or inputs.keys()!=peaks.keys():
        raise ValueError("Peak coverage")
    for step,k in peaks.items():
        if set(samples[step])!=set(range(k-1,k+3)).union(OUTER):
            raise ValueError("Wrong peak shells")
        check(samples[step],step,ck(step),inputs[step])
    interval = group(source/"interval.csv")
    curve = [r for r in ledger(here/"curves.csv") if r["label"]=="reference"]
    if list(interval)!=[int(r["step"]) for r in curve]:
        raise ValueError("Pulse coverage")
    for step,r in zip(interval,curve,strict=True):
        if list(interval[step])!=list(OUTER):
            raise ValueError("Wrong segment")
        path = ck(step) if step<3687 else reference/"step-3687.h5"
        check(interval[step],step,path,r["sha256"])
    t = [float(r["seconds"]) for r in curve]
    for k in OUTER:
        rows = [sample[k] for sample in interval.values()]
        powers = {key:integrate(t,[r[key]*LSUN for r in rows]) for key in POWERS}
        storage = (rows[-1]["E"]-rows[0]["E"])*rows[0]["volume"]
        for i,method in enumerate(("trapezoid","quadratic")):
            terms = {key:pair[i] for key,pair in powers.items()}
            pv = rows[0]["pressure"]*rows[0]["volume"]
            yield dict(zone=k,method=method,**terms,storage=storage,
                       rate_minus_storage=terms["rate"]-storage,initial_pV=pv,
                       gas_loss_per_pV=(terms["continuum"]+terms["lines"])/pv)


if __name__=="__main__":
    root,reference,source,dest = map(Path,sys.argv[1:])
    write(dest,list(summarize(root,reference,source)))
