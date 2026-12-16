"""Check exported IR intervals against both the native and angular records."""
from collections import defaultdict
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

from check_guarded_lw import native, rows, save
from compare_cloud_states import shell_volume

ROOT=Path(__file__).resolve().parents[1]/"docs/verification/z19-ion-secant/characteristics/coupled/restart"
MIXED=ROOT/"transition/mixed"
FOLDERS={230:ROOT/"through230",234:MIXED/"leg",260:MIXED/"early260/leg",292:MIXED/"early292/leg"}
EPS=math.ulp(1.)


def projection(path):
    with tempfile.TemporaryDirectory() as tmp:
        state,history=Path(tmp)/"state.h5",Path(tmp)/"history.bin"
        for src,dataset,dest in ((path,"/native",state),(state,"/state/ir_history",history)):
            subprocess.run(["h5dump","-b","NATIVE","-d",dataset,"-o",dest,src],check=True,
                           stdout=subprocess.DEVNULL)
        # Material projection writes the two means and explicitly zeros
        # the low words reserved for the original TimeRays solver.
        values=struct.unpack("=20200d",history.read_bytes())
        assert not any(values[10100:])
        return values[:10100]


def verify(record,path,r,means):
    step,k=int(record["step"]),int(record["shell"])
    bath=float(record["bath"])
    start=defaultdict(lambda:(0.,0.))
    integral=defaultdict(float)
    pieces=[[],[]]
    for item in rows(path/f"{step}-{k}.csv"):
        for key in ("sha256","step","shell","time_s","time_lo_s"):
            assert record[key]==item[key]
        j=int(item["annulus"])
        side=("inward","outward").index(item["direction"])
        group=(j,side)
        assert 1<=j<=k and float(item["bath_erg_cm3"])==bath
        a,b=r[j-1:j+1]
        assert (a,b)==(float(item["b_min_cm"]),float(item["b_max_cm"]))
        x,y=map(float,(item["stop_cm"],item["stop_lo_cm"]))
        u,v=start[group]
        d=float(item["width_cm"])
        assert (x,y)>(u,v) and d>0 and math.isclose(d,math.fsum((x,y,-u,-v)),rel_tol=2*EPS)
        start[group]=(x,y)
        mean=float(item["excess_erg_cm3"])
        assert abs(float(item["half_erg_cm3"]))<=bath+mean<math.inf
        integral[group]+=mean*d
        pieces[side].append(math.pi*(b-a)*(b+a)*mean*d)
    assert len(start)==2*k
    for (j,side),(length,tail) in start.items():
        # Native means are stored by direction, annulus, then shell.
        idx=5050*side+(j-1)*(202-j)//2+k-j
        assert tail==0 and integral[j,side]/length==means[idx]
    v=shell_volume(r[k-1],r[k])
    inward,outward=(math.fsum(x)/v for x in pieces)
    norm=math.fsum(map(abs,pieces[0]+pieces[1]))/v
    err=abs(math.fsum((inward,outward,-float(record["excess"]))))
    # The independent sum uses rounded, reduced profiles. Bound the
    # difference by two sequential accumulations of all terms, each
    # involving at most eight arithmetic operations per piece.
    count=sum(map(len,pieces))
    assert err<=16*count*EPS*norm
    return dict(step=step,shell=k,pieces=count,inward=inward,outward=outward,
                absolute_error=err,over_absolute_sum=err/norm if norm else 0.)


def check(path,target):
    records=iter(rows(path/"fields.csv"))
    results=[]
    for k,folder in FOLDERS.items():
        bundle=folder/f"checkpoint-{k}"
        _,clock,state=native(folder,k)
        means=projection(bundle/"stream.h5")
        for shell in (1,14,28,100):
            row=next(records)
            assert (int(row["step"]),int(row["shell"]))==(k,shell)
            assert (float(row["time_s"]),float(row["time_lo_s"]))==clock
            assert row["sha256"]==(bundle/"sha256").read_text().strip()
            results.append(verify(row,path,state["r"],means))
    assert next(records,None) is None
    save(target,results)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected EXPORT_FOLDER NEW_CSV")
    check(*map(Path,sys.argv[1:]))
