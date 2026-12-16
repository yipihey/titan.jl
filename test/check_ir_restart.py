"""Compare an independently resumed IR step with its uninterrupted counterpart.

Require equality of the controller and scientific data, including the
material HDF5 nested in the restart. Cache hits and container sizes are
recorded separately and must reconcile with total requests and file sizes.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

from check_ir_coupled import rows, save
from check_stream_closure import digest


def selected(folder,table,k):
    result, = [r for r in rows(folder/(table+".csv")) if int(r["step"])==k]
    return result


def compare(left, right, step):
    def exact(a,b,*opts):
        subprocess.run(["h5diff","-q",*opts,a,b],check=True)
    assert left.resolve()!=right.resolve()
    snapshot=Path(f"step-{step}.h5")
    checkpoint=Path(f"checkpoint-{step}")/"stream.h5"
    records=[]
    for label,folder in (("uninterrupted",left),("resumed",right)):
        profile=folder/snapshot
        path=folder/checkpoint
        checksum=digest(path)
        assert checksum==(path.parent/"sha256").read_text().strip()
        restart=selected(folder,"restart",step)
        size=int(restart.pop("bytes"))
        assert size==path.stat().st_size
        calls=int(restart.pop("transfers"))
        hits=int(restart.pop("reuses"))
        assert calls>=0 and hits>=0
        restart["requests"]=calls+hits
        records.append(dict(step=step,run=label,transfers=calls,reuses=hits,bytes=size,
                            profile=digest(profile),checkpoint=checksum,angular=restart["angular"]))
        if folder==left:
            before=restart
        else:
            assert restart==before
    for name in ("steps","work"):
        if name=="work" and not any((p/"work.csv").exists() for p in (left,right)):
            continue
        assert selected(left,name,step)==selected(right,name,step)
    exact(left/snapshot,right/snapshot)
    with TemporaryDirectory() as tmp:
        inputs=[p/checkpoint for p in (left,right)]
        exact(*inputs,"--exclude-path","/native")
        files=[Path(tmp)/name for name in ("a.h5","b.h5")]
        for source,dest in zip(inputs,files,strict=True):
            subprocess.run(["h5dump","-d","/native","-b","NATIVE","-o",dest,source],
                           check=True,stdout=subprocess.DEVNULL)
        exact(*files)
        for p,record in zip(inputs,records,strict=True):
            assert record["checkpoint"]==digest(p)
    return records


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected UNINTERRUPTED RESTARTED STEP NEW_CSV")
    save(Path(sys.argv[4]),compare(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3])))
