"""Verify the original frames and each Float32 parcel field from a complete replay."""
import csv
from collections import Counter
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import struct
import sys


def check(run,path,replay):
    base = run/"export"
    meta = json.loads((replay/"frames.json").read_text())
    orig = json.loads((base/"frames.json").read_text())
    info = meta["parcel_replay"]
    n = len(orig["fields"])
    assert meta["fields"][:n] == orig["fields"]
    with path.open() as stream:
        pressure = "gas_inner" in next(csv.reader(stream))
    names = ["theta","deficit","drive","loss","speed","flux","buoyancy"]
    if pressure:
        names.extend(("q_inner","q_outer"))
    assert [k for k,_ in meta["fields"][n:]] == ["parcel_"+k for k in names]
    assert meta["scalars"][:len(orig["scalars"])] == orig["scalars"]
    offset = 0
    failures = Counter()
    warm = moving = 0
    index = orig["scalars"].index("step")
    start,end = info["first"],info["last"]
    baseline = [f for f in orig["frames"] if start <= f["s"][index] <= end]
    assert len(baseline) == end-start+1
    with path.open() as stream, (base/"frames.f32").open("rb") as raw, (replay/"frames.f32").open("rb") as data:
        rows = csv.DictReader(stream)
        for f,b in zip(meta["frames"],baseline,strict=True):
            count = b["n"]
            assert f["n"]==count and f["off"]==offset and f["s"][:len(b["s"])]==b["s"]
            raw.seek(b["off"])
            assert data.read(n*count*4) == raw.read(n*count*4)
            group = [next(rows) for _ in range(count-1)]
            for i,r in enumerate(group,1):
                assert int(r["step"])==b["s"][index] and int(r["zone"])==i
                a,L,g,U,w,S = (float(r[k]) for k in ("a","ell","g","U","speed","sup"))
                r.update(drive=4*(a*a*S/L)/g,loss=4*(2*a*U*w/L)/g)
                if pressure:
                    with localcontext() as ctx:
                        ctx.prec = 80
                        change = Decimal(r["T"])*Decimal(r["theta"])
                        warm += change >= 0
                        moving += change >= 0 and w > 0
                        for side in ("inner","outer"):
                            temp = Decimal(r["T_"+side])
                            ratio = Decimal(r["eq_"+side]) / (3*Decimal(r["gas_"+side]))
                            r["q_"+side] = ratio*(((temp+change)/temp)**4-1) if change>=0 else math.nan
                            if r["q_"+side] > 1:
                                failures[i,side] += 1
            for k,_ in meta["fields"][n:]:
                reference = struct.pack(f"<{count-1}f",*(float(r[k[7:]]) for r in group))
                assert data.read(len(reference)) == reference
                assert math.isnan(struct.unpack("<f",data.read(4))[0])
            offset = data.tell()
        assert next(rows,None) is None and not data.read(1)
    print(len(baseline),"frames checked",offset,"bytes")
    if pressure:
        print("nonnegative contrasts",warm,"moving",moving,"pressure excesses",dict(failures))


if __name__ == "__main__":
    check(*map(Path,sys.argv[1:]))
