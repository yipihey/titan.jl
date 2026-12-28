"""Match live, cold control and one-step growth hold at each transition."""
from math import fsum
from pathlib import Path
import sys

from compare import compare, ledger, write
from compare_cloud_states import compare as fields


def cost(folder):
    result = []
    for mode in ("control","trial"):
        rows,details = ([r for r in ledger(folder/mode/name) if r["label"]=="both"]
                        for name in ("steps.csv","detail.csv"))
        for i,(r,d) in enumerate(zip(rows,details,strict=True)):
            if r["step"]!=d["step"] or int(d["reject_newton"]):
                raise ValueError("Unexpected attempt history")
            if mode=="trial" and i and int(details[i-1]["reject_error"]) and (
                    float(r["dt_used"])>float(rows[i-1]["dt_used"])):
                raise ValueError("Growth hold violated")
        def total(key):
            return sum(int(r[key]) for r in rows)
        result.append(dict(mode=mode,accepted=len(rows),
                           retries=sum(int(r["reject_error"]) for r in details),
                           transfers=total("transfers"),newton=total("niters"),gmres=total("gmres"),
                           solve_s=fsum(float(r["wall"]) for r in rows),
                           compile_s=fsum(float(r["compile"]) for r in rows),
                           allocated_bytes=sum(int(r["bytes"]) for r in details),
                           escaped_erg=fsum(float(r["escaped_erg"]) for r in rows)))
    return result


def report(root,folder,out,zone):
    first,last,t = {120:(4937,4945,136594544288000.),119:(4775,4782,136594536978000.)}[zone]
    out.mkdir()
    compare(root,folder,out,first=first,last=last,target=(t,0.),front=zone,variants=("control","trial"))
    costs = cost(folder)
    write(out/"cost.csv",costs)
    for i in range(first+1,last+1):
        expected = root/"ck"/f"ck_{i:09d}.h5" if i<last else folder/"reference"/f"step-{i}.h5"
        if any(r["changed"] for r in fields(expected,folder/"control"/f"step-{i}.h5")):
            raise ValueError(f"Control failed to reproduce step {i}")
    files = [
        folder/r["mode"]/f"step-{first+r['accepted']}.h5" for r in costs]
    write(out/"endpoint.csv",list(fields(*files)))


if __name__=="__main__":
    report(*map(Path,sys.argv[1:4]),int(sys.argv[4]))
