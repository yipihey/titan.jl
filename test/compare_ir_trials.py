"""Compare accepted IR trial profiles and integrated powers at identical clocks.

Inputs are verified trial folders. The left side uses either the original
streaming equation or the mixed closure. The right side uses the mixed
closure with the specified number of subdivisions. Refuse interpolation.
"""
import math
from pathlib import Path
import sys

from check_ir_coupled import fields, rows, save, shell_volume
from check_scatter_window import clock


def transport(data,mixed):
    key="transport" if mixed else "power_c"
    return [math.fsum(data[f"{i}/h"]*data[f"{i}/{key}"][k] for i in (1,2)) for k in range(101)]


def matched_work(original,six,adaptive,last):
    """Use only the common warm prefix of the two verified step-200 trials."""
    from check_lw_timing import measure, selected
    assert last>201
    window=range(201,last+1)
    reference=selected(original,"steps",window)
    expected=[(clock(r),float(r["dt"])) for r in reference]
    for name,folder,passes in (("original",original,2),("six",six,6),("adaptive",adaptive,None)):
        data=selected(folder,"steps",window)
        assert [(clock(r),float(r["dt"])) for r in data]==expected
        warm=window[1:]
        record=measure(name,folder,warm,clock(data[0]))
        if passes is None:
            work=selected(folder,"work",warm)
            assert all(a["calls"]==b["calls"] for a,b in zip(data[1:],work,strict=True))
            sweeps=sum(int(r["sweeps"]) for r in work)
            inner=sum(int(r["inner"]) for r in work)
        else:
            sweeps=passes*record["ir_calls"]
            inner=0
        yield dict(**record,sweeps=sweeps,inner=inner)


def refinement_work(base,half,quarter,skip):
    """Include retries and all compilation inside the same physical window."""
    from check_lw_timing import measure, selected
    coarse=rows(base/"steps.csv")
    assert 0<skip<len(coarse)
    first=int(coarse[0]["step"])
    for folder,parts in ((base,1),(half,2),(quarter,4)):
        fine=rows(folder/"steps.csv")
        assert len(fine)==parts*len(coarse)
        for j,r in enumerate(coarse):
            group=fine[parts*j:parts*(j+1)]
            assert all(float(x["dt"])==float(r["dt"])/parts for x in group)
            assert clock(group[-1])==clock(r)
        steps=range(first+parts*skip,first+len(fine))
        record=measure(f"x{parts}",folder,steps,clock(coarse[skip-1]),include_retries=True)
        work=selected(folder,"work",steps)
        assert record["ir_calls"]==sum(int(r["calls"]) for r in work)
        yield dict(**record,sweeps=sum(int(r["sweeps"]) for r in work))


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


def radiation_difference(step,parts,left,right,index,scale):
    """Split the peak angular difference using the integrated ray equation."""
    k=index-1
    a,b=left[0]["r"][k:k+2]
    volume=shell_volume(a,b)
    terms=[]
    for sign,block in ((1,left),(-1,right)):
        stored=block[0]["1/stored"][k]
        terms.append((sign*stored,0.,0.,0.,0.))
        for profile in block:
            for i in ("1/","2/"):
                assert profile[i+"stored"][k]==stored
                h=profile[i+"h"]
                face=profile[i+"power_c"]
                terms.append((0.,sign*h*(face[k]-face[k+1])/volume,
                              sign*h*profile[i+"q"][k],
                              -sign*h*profile[i+"χ"][k]*profile[i+"average"][k],
                              sign*profile[i+"shift"][k]))
                stored=profile[i+"energy"][k]
    values=[math.fsum(column)/scale for column in zip(*terms)]
    diff=(left[-1]["2/energy"][k]-right[-1]["2/energy"][k])/scale
    return dict(step=step,parts=parts,zone=index,inner_cm=a,outer_cm=b,
                scale=scale,difference=diff,incoming=values[0],transport=values[1],
                source=values[2],extinction=values[3],shift=values[4],
                remainder=diff-math.fsum(values))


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
        radiation=[]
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
            quarters=[fields(quarter/f"step-{r['step']}.h5",mixed=True) for r in group]
            last=quarters[-1]
            assert all(s["r"]==coarse["r"] and s["2/bath"]==coarse["2/bath"] for s in quarters)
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
                if key=="2/energy":
                    for division,u,v,which in ((1,[coarse],substeps,"coarse_zone"),
                                                (2,substeps,quarters,"fine_zone")):
                        index=orders[-1][which]
                        radiation.append(radiation_difference(a["step"],division,u,v,index,z[index-1]))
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
        save(dest/"radiation.csv",radiation)


if __name__=="__main__":
    if __debug__ and sys.argv[1:2]==["--refinement-work"] and len(sys.argv)==7:
        save(Path(sys.argv[6]),list(refinement_work(*map(Path,sys.argv[2:5]),int(sys.argv[5]))))
        sys.exit(0)
    if __debug__ and sys.argv[1:2]==["--work"] and len(sys.argv)==7:
        save(Path(sys.argv[6]),list(matched_work(*map(Path,sys.argv[2:5]),int(sys.argv[5]))))
        sys.exit(0)
    if not __debug__ or len(sys.argv) not in (6,7):
        raise SystemExit("Expected LEFT RIGHT SUBSTEPS COUNT NEW_DIR [QUARTER]")
    compare(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),Path(sys.argv[5]),
            None if len(sys.argv)==6 else Path(sys.argv[6]))
