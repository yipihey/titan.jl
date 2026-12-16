"""Compute the range of predictor allowances preserving every recorded decision."""
from decimal import localcontext
from pathlib import Path
import sys

from check_guarded_lw import checkpoint_config, native, permissions, save
from check_lw_stage_energy import RANGES, inspect


def evaluate(path,case):
    pulse=case=="pulse"
    cfg=checkpoint_config(native(path,RANGES[case][0],synthetic=pulse)[0])
    passed,log=permissions(path,cfg)
    assert len(passed)==(0 if pulse else len(log))
    with localcontext() as ctx:
        ctx.prec=60
        stages=list(inspect(path,case,cfg))
    assert len(log)==dict(warm=28,mixed=9,pulse=4)[case]
    # Keep event generation, residuals and verification unchanged. Only
    # rescale the two extra allowances in the intermediate predictor.
    chem=cfg["solver"]["h2_coupling_tol"]
    thermal=cfg["solver"]["newton_tol"]
    for s,r in zip(stages,log,strict=True):
        assert all(r[k]==s[k] for k in ("step","solve","iteration","accepted"))
        if pulse:
            # The sensitivity solve was never attempted. Only the
            # interval guaranteed to keep the exposure veto is known.
            assert r["exposure"]>chem and r["dose"]<chem and s["largest"]<thermal
            assert r["running"]==s["cumulative"]==0
        terms=dict(exposure=r["exposure"]/chem,
                   dose=(r["dose"] if pulse else r["running"])/chem,
                   absorption=(s["largest"] if pulse else s["cumulative"])/thermal)
        factor=max(terms.values())
        assert (factor<=1)==r["accepted"]
        yield dict(case=case,step=s["step"],solve=s["solve"],iteration=s["iteration"],
                   shortened=s["accepted"],limiter=max(terms,key=terms.get),
                   factor=factor,**terms)


def check(path,out):
    grid={case:list(evaluate(path/case,case)) for case in RANGES}
    faint=grid["warm"]+grid["mixed"]
    bright=grid["pulse"]
    least=max(r["factor"] for r in faint)
    veto=min(r["factor"] for r in bright)
    # Two decimal refinements are probes, never new solver defaults.
    assert 0.01<least<=0.1<1<veto
    assert all(r["limiter"]=="exposure" for r in faint+bright)
    for group in (faint,bright):
        print({key:max(r[key] for r in group) for key in ("exposure","dose","absorption")})
    print("Common factor interval",least,veto)
    save(out,faint+bright)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected LIVE_STAGE_DIRECTORY NEW_CSV")
    check(Path(sys.argv[1]),Path(sys.argv[2]))
