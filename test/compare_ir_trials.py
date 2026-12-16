"""Compare accepted IR trial profiles and integrated powers at identical clocks.

Inputs are verified trial folders. The left side uses either the original
streaming equation or the mixed closure. The right side uses the mixed
closure with the specified number of subdivisions. Refuse interpolation.
"""
import math
from pathlib import Path
import sys

from check_ir_coupled import fields, rows, save
from check_scatter_window import clock


def transport(data,mixed):
    key="transport" if mixed else "power_c"
    return [math.fsum(data[f"{i}/h"]*data[f"{i}/{key}"][k] for i in (1,2)) for k in range(101)]


def convergence(steps,field,x,y,z,absolute):
    """Observed order in a common norm, keeping the locations of both maxima."""
    def norm(a,b):
        differences=[abs(u-v)/(1. if absolute else scale)
                     for u,v,scale in zip(a,b,z,strict=True)]
        peak=max(range(len(x)),key=differences.__getitem__)
        return differences[peak],peak+1
    first,i=norm(x,y)
    second,j=norm(y,z)
    order=math.log2(first)-math.log2(second) if min(first,second)>0 else None
    return dict(step=steps[0],half=steps[1],quarter=steps[2],field=field,
                scale="cm/s" if absolute else "relative",coarse_zone=i,fine_zone=j,
                coarse_difference=first,fine_difference=second,observed_order=order)


def compare(left,right,parts,count,dest,quarter=None):
    base=rows(left/"steps.csv")
    fine=rows(right/"steps.csv")
    assert parts>=1 and 0<count<=min(len(base),len(fine)//parts)
    assert base[0]["step"]==fine[0]["step"]
    mixed=(left/"work.csv").is_file()
    assert (right/"work.csv").is_file()
    measurements,intervals=[],[]
    if quarter is not None:
        finest=rows(quarter/"steps.csv")
        assert parts==2 and finest[0]["step"]==base[0]["step"] and len(finest)>=4*count
        orders=[]
    for j,a in enumerate(base[:count]):
        block=fine[j*parts:(j+1)*parts]
        b=block[-1]
        assert clock(a)==clock(b)
        assert all(float(r["dt"])==float(a["dt"])/parts for r in block)
        coarse=fields(left/f"step-{a['step']}.h5",mixed=mixed)
        substeps=[fields(right/f"step-{r['step']}.h5",mixed=True) for r in block]
        assert all(s["r"]==coarse["r"] and s["2/bath"]==coarse["2/bath"] for s in substeps)
        refined=substeps[-1]
        if quarter is not None:
            group=finest[j*4:(j+1)*4]
            assert all(float(r["dt"])==float(a["dt"])/4 for r in group)
            assert clock(group[1])==clock(block[0]) and clock(group[-1])==clock(a)
            last=fields(quarter/f"step-{group[-1]['step']}.h5",mixed=True)
            assert last["r"]==coarse["r"] and last["2/bath"]==coarse["2/bath"]
        for key in ("rho","T","xH2","u","w","2/scalar","2/energy"):
            absolute=key in ("u","w")
            add=coarse["2/bath"] if key.startswith("2/") else 0.
            x=[v+add for v in coarse[key]]
            y=[v+add for v in refined[key]]
            assert absolute or min(y)>0
            if quarter is not None:
                z=[v+add for v in last[key]]
                assert absolute or min(z)>0
                orders.append(convergence((a["step"],b["step"],group[-1]["step"]),key,x,y,z,absolute))
            diffs=[(p-q)/(1. if absolute else q) for p,q in zip(x,y,strict=True)]
            k=max(range(len(x)),key=lambda k:abs(diffs[k]))
            measurements.append(dict(step=a["step"],trial=b["step"],field=key,
                scale="cm/s" if absolute else "relative",index=k+1,
                left=x[k],right=y[k],signed=diffs[k],first=diffs[0]))
        face=transport(coarse,mixed)
        trial=list(map(math.fsum,zip(*(transport(s,True) for s in substeps),strict=True)))
        diff=[x-y for x,y in zip(face,trial,strict=True)]
        peak=max(range(len(diff)),key=lambda k:abs(diff[k]))
        intervals.append(dict(step=a["step"],trial=b["step"],time=a["time"],low=a["time_lo"],
            dt=a["dt"],face=peak+1,transport_difference_erg=diff[peak],
            peak_trial_erg=max(map(abs,trial)),escaped_h2_erg=a["escaped_erg"],
            trial_h2_erg=math.fsum(float(r["escaped_erg"]) for r in block),
            imbalance_erg=a["imbalance"],trial_imbalance_erg=math.fsum(float(r["imbalance"]) for r in block)))
    dest.mkdir()
    save(dest/"profiles.csv",measurements)
    save(dest/"budgets.csv",intervals)
    if quarter is not None:
        save(dest/"order.csv",orders)


if __name__=="__main__":
    if not __debug__ or len(sys.argv) not in (6,7):
        raise SystemExit("Expected LEFT RIGHT SUBSTEPS COUNT NEW_DIR [QUARTER]")
    compare(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),Path(sys.argv[5]),
            None if len(sys.argv)==6 else Path(sys.argv[6]))
