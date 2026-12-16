"""Remove only the LW timestep score offline and flag shielding extrapolation.

The controller experiment keeps each attempted state fixed. Temperature
coverage refers to the accepted endpoint only. No rate is evaluated here.
"""
from itertools import groupby
import math
from pathlib import Path
import sys

from check_cloud_error import signed_log_error
from check_ir_restart import check_errors
from check_lw_shielding import mixed_contract, planck
from check_scatter_window import clock, rows, save, snapshot


def controls(leg):
    for n,group in groupby(rows(leg/"errors.csv"),key=lambda r:int(r["step"])):
        verified = check_errors(leg,n)
        attempts = groupby(group,key=lambda r:r["dt"])
        for (dt,terms),result in zip(attempts,verified,strict=True):
            # E is a redundant maximum across groups. Keeping it would
            # accidentally retain LW when it is the largest group.
            other = max((r for r in terms if r["family"] not in ("E","E3")),
                        key=lambda r:float(r["value"]))
            peak = float(other["value"])
            assert dt == result["dt"] and max(peak,float(result["LW"])) == result["peak"]
            yield dict(**result,other=other["family"],without_lw=peak,
                       accepted_without_lw=int(peak <= float(other["limit"])))


def study(legs):
    """Bound additional retries under a strict relative LW criterion.

    Only the shell that maximized the actual LW score was recorded.
    An alternative score there can prove a failure, never a pass.
    """
    seen={}
    for leg in legs:
        records=[r for r in rows(leg/"errors.csv") if r["family"]=="E3"]
        for attempt,r in zip(controls(leg),records,strict=True):
            n=attempt["step"]
            assert int(r["step"])==n and r["dt"]==attempt["dt"]
            assert r["value"]==attempt["LW"] and float(r["emax"])==attempt["peak"]
            key=n,attempt["attempt"]
            # Compare the full saved witness before dropping a replay overlap.
            if key in seen:
                assert seen[key]==(attempt,r)
                continue
            seen[key]=attempt,r
            assert min(float(r[k]) for k in ("before","mid","after"))>0
            mid=float(r["mid"])
            unit=dict(r,weight="1")
            relative=abs(signed_log_error(unit,0.,mid))
            offset=abs(signed_log_error(unit,float(r["scale"]),mid))
            limit=float(r["limit"])
            yield dict(**attempt,lw_shell=r["k"],weight=r["weight"],floor=r["scale"],
                       rtol=r["rtol"],limit=limit,relative=relative,offset_only=offset,
                       extra_rejection=int(attempt["accepted"] and relative>limit),
                       offset_rejection=int(attempt["accepted"] and offset>limit))


def coverage(origin,leg):
    initial,contract = mixed_contract(origin)
    edges = initial.config["radiation"]["edges_ev"]
    assert edges[1:3] == [11.2,13.58993546844375]
    for row in rows(leg/"steps.csv"):
        n = int(row["step"])
        snap = snapshot(leg/f"checkpoint-{n}",contract)
        assert clock(row) == (snap.time,snap.time_lo) and snap.config == initial.config
        T,E,x = (snap.state[key] for key in ("T","E_3","x_chem_2"))
        assert len(T) == len(E) == len(x) and min(T)>0 and min(E)>=0
        # Pinned AtomicData.h2_lw_shield documents [10, 10000] K.
        outside = [k for k,t in enumerate(T) if not 10 <= t <= 10000]
        thermal = planck(T[0],edges[1:3])
        yield dict(step=n,centre_T=T[0],centre_E=E[0],planck=thermal,
                   min_T=min(T),max_T=max(T),outside=len(outside),
                   shells=" ".join(str(k+1) for k in outside),
                   max_h2_outside=max((x[k] for k in outside),default=None),
                   centre_over_planck=E[0]/thermal)


if __name__ == "__main__":
    if __debug__ and len(sys.argv)>=4 and sys.argv[1]=="--study":
        report=list(study(map(Path,sys.argv[3:])))
        accepted=[r["step"] for r in report if r["accepted"]]
        assert accepted==list(range(accepted[0],accepted[-1]+1))
        save(Path(sys.argv[2]),report)
        sys.exit(0)
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected ORIGIN LEG NEW_DIRECTORY")
    origin,leg,dest = int(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3])
    attempts,states = list(controls(leg)),list(coverage(origin,leg))
    assert [r["step"] for r in attempts if r["accepted"]] == [s["step"] for s in states]
    dest.mkdir()
    save(dest/"controller.csv",attempts)
    save(dest/"coverage.csv",states)
