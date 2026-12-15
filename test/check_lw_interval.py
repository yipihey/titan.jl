"""Reconcile complete intervals from the common state at 66 to the clock of 93.

Use the independently checked native leg reports. This table counts
accepted advances and their controller retries, excluding separate
diagnostic runs and the failed offline attempt at 73.
"""
from pathlib import Path
import math
import sys

from cloud_prefix import clock_after
from check_stream_lw_blocks import rows
from check_lw_moments import write_rows


def collect(paths, start):
    def joined(name):
        return [r for path in paths for r in rows(path/(name+".csv"))]
    clock = start
    data = []
    for k,(s,b) in enumerate(zip(joined("steps"), joined("restart"), strict=True),67):
        assert int(s["step"]) == int(b["step"]) == k
        dt = float(s["dt"])
        assert 0 < dt < math.inf
        clock = clock_after(clock,dt)
        assert clock == (float(s["time"]),float(s["time_lo"]))
        data.append((s,b))
    return data


def summary(label, data, powers):
    assert len(data)==len(powers)
    within = []
    for (s,b),(step,flux,target) in zip(data,powers,strict=True):
        assert s["step"]==step
        assert math.isfinite(flux) and math.isfinite(target)
        if flux or target:
            within.append(abs(flux-target)/max(abs(flux),abs(target)))
    def total(which, key):
        return sum(int(pair[which][key]) for pair in data)
    return dict(mode=label,count=len(data),end_step=data[-1][0]["step"],
                n_newton_retries=total(1,"newton_rejections"),n_error_retries=total(1,"error_rejections"),
                accepted_newton=total(0,"niters"),all_gmres=total(0,"gmres"),
                ir_calls=total(0,"calls"),transfers=total(1,"transfers"),
                h2_escape_erg=math.fsum(float(s["escaped_erg"]) for s,_ in data),
                opposite=sum(f*t<0 for _,f,t in powers),max_signed_difference=max(within))


def check(series, history, previous, chain, checked, out):
    reference = rows(series/"steps.csv")
    anchor = reference[65]
    assert anchor["step"]=="66"
    clock = float(anchor["time"]),float(anchor["time_lo"])
    control = list(zip(reference,rows(series/"restart.csv"),strict=True))[66:93]
    cursor = clock
    for k,(s,b) in enumerate(control,67):
        assert int(s["step"]) == int(b["step"]) == k
        cursor = clock_after(cursor,float(s["dt"]))
        assert cursor == (float(s["time"]),float(s["time_lo"]))
    trial = collect([previous/"path",previous/"retry/full",chain],clock)
    assert all(trial[-1][0][k]==control[-1][0][k] for k in ("time","time_lo"))
    flux = [(r["step"],float(r["flux_erg_s"]),float(r["target_erg_s"]))
            for r in rows(history)[66:93]]
    centres = [r for directory,mode in ((previous/"checked","original"),
               (previous/"retry/verified","full"),(checked,"conditional"))
               for r in rows(directory/"centres.csv") if r["mode"]==mode]
    actual = []
    for (s,b),v in zip(trial,centres,strict=True):
        assert all(v[k]==s[k] for k in ("step","time","time_lo","dt"))
        assert v["angular"]==b["angular"] and v["dt_next"]==b["dt_next"]
        actual.append((v["step"],float(v["measured"]),float(v["required"])))
    write_rows(out,[summary("original",control,flux),summary("conditional",trial,actual)])


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=7:
        raise SystemExit("Enable assertions and supply REFERENCE HISTORY WINDOW CHAIN AUDIT OUTPUT")
    check(*map(Path,sys.argv[1:]))
