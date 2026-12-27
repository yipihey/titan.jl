"""Compare discrete surface detections within brackets of accepted states."""
from math import isfinite, pi, sqrt
from pathlib import Path
import sys

from density import ledger, read, remaining, write


def clock(row):
    return float(row["time"]),float(row["time_lo"])


def sequence(rows,label):
    result = [r for r in rows if r["label"]==label]
    for a,b in zip(result,result[1:]):
        if int(b["step"])!=int(a["step"])+1 or remaining(clock(a),clock(b))<=0:
            raise ValueError("Missing or misordered accepted states")
    return result


def bracket(rows,detect):
    if not rows or detect(rows[0]):
        raise ValueError("Missing pre-event sample")
    for i in range(1,len(rows)):
        if detect(rows[i]):
            n = 1
            while i+n<len(rows) and detect(rows[i+n]):
                n += 1
            return rows[i-1],rows[i],n
    raise ValueError("No detection in interval")


def report(fine,formation,shock):
    _,t,s = read(fine/"ck"/"ck_000000000.h5",precise=True)
    if t!=(0.,0.):
        raise ValueError("Nonzero initial time")
    unit = sqrt(3*pi/(32*6.67430e-8*s["rho"][0]))
    for name,table,detect in (
        ("flag",formation,lambda r:r["formed"]=="true"),
        ("shock",shock,lambda r:isfinite(float(r["shock_Rsun"])))):
        rows = ledger(table)
        a,b,n = bracket(sequence(rows,"reference"),detect)
        c,d,m = bracket(sequence(rows,"trial"),detect)
        yield dict(event=name,ref_step=b["step"],trial_step=d["step"],ref_consecutive=n,
                   trial_consecutive=m,tff_s=unit,shift_tff=remaining(clock(b),clock(d))/unit,
                   lower_tff=remaining(clock(b),clock(c))/unit,
                   upper_tff=remaining(clock(a),clock(d))/unit,
                   rho_ref=b["rho"],rho_trial=d["rho"],shock_ref=b["shock_Rsun"],
                   shock_trial=d["shock_Rsun"])


if __name__=="__main__":
    out,*inputs = map(Path,sys.argv[1:])
    write(out,list(report(*inputs)))
