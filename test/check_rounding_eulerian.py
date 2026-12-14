"""Compare the two-step analytic H2 regression with two solver revisions."""
from pathlib import Path
import subprocess
import sys
from check_radiation_trace import rows, save
from compare_cloud_states import read


def compare(before,after):
    subprocess.run(["h5diff",before/"ck/ck_000000000.h5",after/"ck/ck_000000000.h5"],check=True)
    def controls(root):
        return [{k:v for k,v in r.items() if k!="wall_s"} for r in rows(root/"solver.csv")]
    log = controls(before)
    assert log==controls(after) and [r["step"] for r in log]==["1","2"]
    assert (before/"conservation.csv").read_bytes()==(after/"conservation.csv").read_bytes()
    def state(root):
        return read(root/"ck/ck_000000002.h5",include_h2=False,precise=True)
    cfg,t,a = state(before)
    other,u,b = state(after)
    assert cfg==other and t==u and a.keys()==b.keys()
    for key,x in a.items():
        diffs = [abs(v-w) for v,w in zip(x,b[key],strict=True)]
        scale = max(map(abs,x))
        yield dict(field=key,count=sum(v>0 for v in diffs),absolute=max(diffs),
                   scale=scale,relative_sup=max(diffs)/scale if scale else None)


if __name__=="__main__":
    save(Path(sys.argv[3]),list(compare(*map(Path,sys.argv[1:3]))))
