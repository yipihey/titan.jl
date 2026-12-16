"""Reproduce the TR radiation guard per shell, with and without LW.

This diagnostic holds all converged midpoint states fixed. Removing the
positive power from the score does not change a radiation equation.
"""
from itertools import groupby
from pathlib import Path
import math
import sys

from check_ir_coupled import B, C_LIGHT, GAMMA, rows, save
from check_ir_restart import check_errors, compare, selected


def energies(dt,cell):
    assert [int(r["group"]) for r in cell]==list(range(2,7))
    tr=GAMMA*dt
    mass,cs,v=(float(cell[0][key]) for key in ("mass","cs","volume"))
    assert 0<mass<math.inf and 0<cs<math.inf and 0<v<math.inf
    acoustic=mass*(cs*cs)
    powers=[]
    for r in cell:
        assert float(r["tr_dt"])==tr
        assert all(r[k]==cell[0][k] for k in ("volume","mass","cs"))
        opacity,energy,residual=(float(r[k]) for k in ("opacity","energy","residual"))
        assert 0<=opacity<math.inf and 0<=energy<math.inf and math.isfinite(residual)
        slope=v/tr+0.5*mass*(C_LIGHT*opacity)
        powers.append(max(0.,residual-slope*energy))
    return group_budget(int(cell[0]["shell"]),tr*(1+B),acoustic,powers)


def group_budget(shell,duration,acoustic,powers):
    """Positive powers for groups 2–6 at fixed stage coefficients."""
    assert len(powers)==5 and min(powers)>=0
    # Keep summation order and re-sum the retained groups from scratch.
    # Subtracting LW after the sum can erase the other groups.
    total=other=0.
    for g,power in enumerate(powers,2):
        total+=power
        if g!=3:
            other+=power
    leader=2+powers.index(max(powers)) if total else 0
    erg=duration*total
    return dict(shell=shell,group=leader,erg=erg,acoustic=acoustic,
                fraction=erg/acoustic,without_lw=duration*other/acoustic,
                **{f"group_{g}":duration*p/acoustic for g,p in enumerate(powers,2)})


def audit(folder,replay):
    header=rows(replay/"midpoints.csv")
    checks=groupby(rows(replay/"groups.csv"),key=lambda r:int(r["call"]))
    for r in rows(replay/"steps.csv"):
        n=int(r["step"])
        compare(folder,replay,n)
        assert check_errors(folder,n)==check_errors(replay,n)
    for i,(mid,(call,group)) in enumerate(zip(header,checks,strict=True),1):
        assert i==call
        step,attempt=int(mid["step"]),int(mid["attempt"])
        dt=float(mid["dt_s"])
        if attempt==1:
            assert dt==float(selected(folder,"restart",step-1)["dt_next"])
        cells=[energies(dt,list(c)) for _,c in groupby(group,key=lambda r:r["shell"])]
        assert [x["shell"] for x in cells]==list(range(1,101))
        peak=max(cells,key=lambda x:x["fraction"])
        for k in ("shell","group","erg","acoustic","fraction"):
            assert peak[k]==float(mid[k]), (k,peak[k],mid[k])
        limit=float(mid["limit"])
        lw=max(cells,key=lambda x:x["group_3"])
        other=max(cells,key=lambda x:x["without_lw"])
        yield dict(step=step,attempt=attempt,dt=dt,limit=limit,**peak,
                   max_lw=lw["group_3"],lw_shell=lw["shell"] if lw["group_3"] else None,
                   max_other=other["without_lw"],other_shell=other["shell"],
                   retry=mid["retry"],retry_without_lw=str(other["without_lw"]>limit).lower())


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected ORIGINAL REPLAY NEW_CSV")
    save(Path(sys.argv[3]),list(audit(Path(sys.argv[1]),Path(sys.argv[2]))))
