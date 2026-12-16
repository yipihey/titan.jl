"""Reconcile the independent ray integral and the effect of shifting one source boundary."""
import math
from pathlib import Path
import sys

from check_ir_coupled import fields, rows, save


def records(path):
    data={}
    for row in rows(path):
        key=tuple(int(row[k]) for k in ("step","parts","k","count"))
        assert key not in data
        data[key]={k:float(v) for k,v in row.items()}
        assert all(map(math.isfinite,data[key].values()))
    return data


def compare(mixed,folder):
    targets=rows(mixed/"quarter-check/compared/radiation.csv")
    quadrature=records(folder/"quadrature.csv")
    trial=records(folder/"duration.csv")
    cap=rows(folder/"capacity.csv")
    counts=sorted({key[-1] for key in quadrature})
    assert len(counts)>=2 and len(targets)==8
    assert len(quadrature)==24*len(counts) and len(trial)==8*len(counts)
    assert len(cap)==56
    profiles={}
    for parts,name in ((1,"leg"),(2,"half"),(4,"quarter")):
        last=230+4*parts
        history=iter(r for r in cap if int(r["last"])==last)
        for n in range(231,last+1):
            f=fields(mixed/name/f"step-{n}.h5",mixed=True)
            for stage in (1,2):
                r=next(history)
                assert (int(r["n"]),int(r["stage"]))==(n,stage)
                assert int(r["free"])>=int(r["retained"])==f[f"{stage}/pieces"]
                assert 0<=float(r["peak"])<math.inf
            if (n-230)%parts==0:
                profiles[230+(n-230)//parts,parts]=f
        assert next(history,None) is None
    for r in targets:
        step,parts,k=(int(r[key]) for key in ("step","parts","zone"))
        scale=float(r["scale"])
        fine=2*parts
        a,b=profiles[step,parts],profiles[step,fine]
        assert a["r"]==b["r"] and a["2/h"]==2*b["2/h"]
        assert profiles[step,4]["2/energy"][k-1]+b["2/bath"]==scale
        before=float(r["difference"])
        values=[]
        for count in counts:
            for part in (1,2,4):
                x=quadrature[step,part,k,count]
                assert x["saved"]==x["uncapped"]==profiles[step,part]["2/energy"][k-1]
                assert x["bath"]==b["2/bath"]
            c=quadrature[step,parts,k,count]
            f=quadrature[step,fine,k,count]
            test=trial[step,fine,k,count]
            assert [test["inner"],test["outer"]]==a["r"][k-1:k+1]
            assert test["length"]==b["2/h"] and test["extended"]-f["energy"]==test["change"]
            assert (c["saved"]-f["saved"])/scale==before
            difference=(c["energy"]-f["energy"])/scale
            duration=test["change"]/scale
            values.append((difference,duration))
        direct,change=values[-1]
        yield dict(step=step,parts=parts,zone=k,original=before,direct=direct,
                   duration=change,remaining=direct-change,
                   direct_refinement=direct-values[-2][0],duration_refinement=change-values[-2][1])


def linear_check(mixed,linear):
    targets={(int(r["step"]),int(r["zone"])) for r in rows(mixed/"quarter-check/compared/radiation.csv")}
    targets.update((234,k) for k in range(1,101))
    profiles={}
    for parts,name in ((1,"leg"),(2,"half"),(4,"quarter")):
        for step in range(231,235):
            n=230+(step-230)*parts
            profiles[step,parts]=fields(mixed/name/f"step-{n}.h5",mixed=True)
    data={}
    for row in rows(linear/"energy.csv"):
        key=tuple(int(row[k]) for k in ("step","k","parts","count","sub"))
        assert key not in data and math.isfinite(float(row["energy"]))
        data[key]=float(row["energy"])
    counts=sorted({key[3] for key in data})
    assert len(counts)>=2 and len(data)==len(targets)*3*len(counts)*2
    for step,k in sorted(targets):
        bath=profiles[step,4]["2/bath"]
        def energy(parts,count=counts[-1],sub=4):
            return data[step,k,parts,count,sub]
        scale=bath+profiles[step,4]["2/energy"][k-1]
        fixed=[profiles[step,n]["2/energy"][k-1] for n in (1,2,4)]
        values=[energy(n) for n in (1,2,4)]
        assert min(values)+bath>0 and scale>0
        spatial=max(abs(energy(n)-energy(n,counts[-2])) for n in (1,2,4))
        path=max(abs(energy(n)-energy(n,sub=2)) for n in (1,2,4))
        yield dict(step=step,zone=k,scale=scale,fixed_12=(fixed[0]-fixed[1])/scale,
                   fixed_24=(fixed[1]-fixed[2])/scale,linear_12=(values[0]-values[1])/scale,
                   linear_24=(values[1]-values[2])/scale,
                   shell_quadrature=spatial/scale,path_quadrature=path/scale)


if __name__=="__main__":
    if not __debug__ or len(sys.argv) not in (4,6):
        raise SystemExit("Expected MIXED_FOLDER RAY_CHECK NEW_CSV [LINEAR_CHECK NEW_CSV]")
    dest=Path(sys.argv[3])
    assert not dest.exists()
    save(dest,list(compare(*map(Path,sys.argv[1:3]))))
    if len(sys.argv)==6:
        path=Path(sys.argv[5])
        assert not path.exists()
        save(path,list(linear_check(Path(sys.argv[1]),Path(sys.argv[4]))))
