"""Remove only the LW timestep score offline and flag shielding extrapolation.

The controller experiment keeps each attempted state fixed. Temperature
coverage refers to the accepted endpoint only. No rate is evaluated here.
"""
from itertools import groupby
from pathlib import Path
import sys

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
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected ORIGIN LEG NEW_DIRECTORY")
    origin,leg,dest = int(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3])
    attempts,states = list(controls(leg)),list(coverage(origin,leg))
    assert [r["step"] for r in attempts if r["accepted"]] == [s["step"] for s in states]
    dest.mkdir()
    save(dest/"controller.csv",attempts)
    save(dest/"coverage.csv",states)
