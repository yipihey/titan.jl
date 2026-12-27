"""Radial profiles at the same central density on two identical fixed meshes."""
from math import expm1, fsum, isfinite, log, log10
from pathlib import Path
import sys

from density import file_digest, read, checkpoint_config, ledger, trial_paths, write


def bracket(paths, step, row, label):
    result = []
    for index, side in ((step-1, "before"), (step, "after")):
        path = paths[index]
        if file_digest(path) != row[label+"_"+side]:
            raise ValueError(f"Different checkpoint at {path}")
        cfg, clock, state = read(path, precise=True)
        result.append((checkpoint_config(cfg), clock, state))
    (cfg, t0, a), (other, t1, b) = result
    if cfg != other or t1 <= t0 or a["r"] != b["r"]:
        raise ValueError("Expected an unchanged fixed mesh and increasing time")
    lo, hi = (log10(s["rho"][0]/1.6735575e-24) for s in (a,b))
    f = (float(row["logn"])-lo)/(hi-lo)
    if not 0 < f <= 1:
        raise ValueError("Invalid crossing")
    span = (hi-lo)*log(10)
    return cfg, a, b, f, expm1(f*span)/expm1(span)


def profile_delta(level, field, ref, trial):
    tails = {"rho":"rho_lo", "E_1":"ir_lo"}
    def values(s):
        data = s[field]
        tail = s.get(tails.get(field))
        return [fsum((x,y)) for x,y in zip(data,tail,strict=True)] if tail else data

    def interpolate(pair):
        _, a, b, f, linear = pair
        for x,y in zip(values(a),values(b),strict=True):
            if not (isfinite(x) and isfinite(y)):
                raise ValueError("Nonfinite profile")
            if field == "rho":
                value = x*10**(f*log10(y/x))
            else:
                value = x+f*(y-x)
            yield value, abs(y-x), x+linear*(y-x)

    p, q = [list(interpolate(pair)) for pair in (ref,trial)]
    diff = [abs(x[0]-y[0]) for x,y in zip(p,q,strict=True)]
    alt = [abs(x[2]-y[2]) for x,y in zip(p,q,strict=True)]
    k = max(range(len(diff)),key=diff.__getitem__)
    peak = max(abs(x[0]) for x in p)
    return dict(logn=level,field=field,index=k+1,ref=p[k][0],trial=q[k][0],
                max_abs=diff[k],ref_peak=peak,relative_sup=diff[k]/peak if peak else "",
                ref_step_span=p[k][1],trial_step_span=q[k][1],linear_density_max_abs=max(alt))


def report(table, fine, split, folders):
    paths = dict(trial_paths(split,folders))
    for row in ledger(table):
        step = int(row["ref_step"])
        files = {i:fine/"ck"/f"ck_{i:09d}.h5" for i in (step-1,step)}
        ref = bracket(files,step,row,"ref")
        trial = bracket(paths,int(row["trial_step"]),row,"trial")
        if ref[0] != trial[0] or ref[1]["r"] != trial[1]["r"] or ref[1]["r"][0] != 0:
            raise ValueError("Expected identical configuration and faces from origin")
        for field in ("rho","T","u","w","x_chem_2","E_1","F_1"):
            yield profile_delta(row["logn"],field,ref,trial)


if __name__=="__main__":
    out,table,fine,split,*folders = map(Path,sys.argv[1:])
    write(out,list(report(table,fine,split,folders)))
