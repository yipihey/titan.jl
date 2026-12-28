"""Check the retained coupled experiments and the frozen angular response."""
import csv
from itertools import product
from math import isfinite
from pathlib import Path
import sys


def load(folder, name, keys):
    rows = {}
    with (folder/name).open() as stream:
        for raw in csv.DictReader(stream):
            row = {k:({"true":1,"false":0}[x] if x in ("true","false") else float(x))
                   for k,x in raw.items()}
            key = tuple(row[k] for k in keys)
            assert key not in rows and all(map(isfinite,row.values()))
            rows[key] = row
    return rows


def check(folder):
    runs = load(folder,"coupled.csv",("mirror","tie","slab","n","parts"))
    flag = (0,1)
    meshes = (4,8,16,32,64,128)
    assert set(runs)==set(product(flag,flag,flag,meshes,(16,32)))
    assert len({r["time_s"] for r in runs.values()})==1
    assert all(r["steps"]==r["parts"] and r["ledger"]>=0 for r in runs.values())
    # Compare the observed sensitivity to each change with halving dt on this mesh.
    for tie,slab in product(flag,flag):
        def flux(mirror,parts):
            return runs[mirror,tie,slab,128,parts]["flux"]
        change = abs(flux(1,32)-flux(0,32))
        temporal = max(abs(flux(m,16)-flux(m,32)) for m in flag)
        assert change>temporal
        print(f"tie={tie} slab={slab} boundary={change:.6g} time={temporal:.6g}")
    print("Maximum cumulative normalized ledger defect",max(r["ledger"] for r in runs.values()))
    rays = load(folder,"response.csv",("source","fraction","k"))
    targets = (160,162,166)
    assert set(rays)==set(product((121,122,123,124,130,150),(.005,.01),targets))
    for k in targets:
        rows = [r for r in rays.values() if r["k"]==k]
        assert len({(r["h"],r["f"]) for r in rows})==1
        assert all(r["travel"]>r["dt"] and r["tie"]==1 for r in rows)
        assert 0<rays[123,.005,k]["dh"]<rays[123,.01,k]["dh"]


if __name__=="__main__":
    check(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent)
