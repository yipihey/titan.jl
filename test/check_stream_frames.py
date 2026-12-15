"""Independently reconstruct packed IR profiles and histories from the two stage integrals."""
import gzip
import json
import math
from pathlib import Path
import struct
import sys

from check_ir_coupled import C_LIGHT, Emission, fields, rows, shell_volume, stage
import explorer_profiles as profiles


def check(trial, view):
    _, stride = profiles.inspect_snapshot(view)
    raw = profiles.frame_delta(profiles.interleave(gzip.decompress((view/profiles.BINARY).read_bytes())),
                               stride, decode=True)
    index = json.loads((view/"frames.json").read_bytes())
    names = [field[0] for field in index["fields"]]
    source = Emission(100)
    old, angular = [0.]*100, [0.]*100
    escaped, emitted, errors = [], [], []
    adjusted, lines = [], []
    frames = index["frames"]
    assert len(frames) > 1
    for k, (frame, row) in enumerate(zip(frames[1:], rows(trial/"steps.csv"), strict=True), 1):
        assert k == int(row["step"]) and frame["n"] == frames[0]["n"] == 100
        data = fields(trial/f"step-{k}.h5")
        r = data["r"]
        vol = [shell_volume(a,b) for a,b in zip(r[:-1],r[1:],strict=True)]
        shift = []
        for i in (1,2):
            old, angular, budget = stage(data,i,row,old,angular,vol,data["1/bath"],source,True)
            escaped.append(budget["ray"])
            emitted.append(budget["raw"])
            errors.append(budget["shell"])
            shift.append(budget["ray"] - budget["lab"])
        # The standard Titan ledger uses reconstructed lab power.
        # Replace that boundary contribution with the one in the energy row.
        adjusted.append(abs(math.fsum([float(row["imbalance"]), *shift])))
        lines.append(float(row["escaped_erg"]))
        values = {"energy":angular, "scalar":old,
                  "difference":[x-y for x,y in zip(old,angular,strict=True)]}
        h1,h2 = data["1/h"],data["2/h"]
        for i in ("1/","2/"):
            data[i+"source"] = [q-chi*j for q,chi,j in zip(data[i+"q"], data[i+"χ"],
                                                           data[i+"average"], strict=True)]
        for name,key in (("ray","power_c"),("lab","lab"),("source","source")):
            start = 0 if name == "source" else 1
            values[name] = [C_LIGHT*((h1*x+h2*y)/(h1+h2)) for x,y in
                            zip(data["1/"+key][start:],data["2/"+key][start:],strict=True)]
        for name, array in values.items():
            offset = 400*names.index("stream_"+name)
            start = frame["off"]+offset
            assert raw[start:start+400] == struct.pack("<100f",*array), (k,name)
            if k == 1:
                assert all(map(math.isnan,struct.unpack_from("<100f",raw,frames[0]["off"]+offset)))
        signed = math.fsum(emitted)
        out = math.fsum(escaped)
        storage = math.fsum(v*abs(d) for v,d in zip(vol,values["difference"],strict=True))
        s = dict(zip(index["scalars"],frame["s"],strict=True))
        assert s["step"] == k
        for name,value in (("emission",signed),("out",out),("fraction",out/signed),
                           ("storage",storage/signed)):
            # Julia uses pairwise volume sums and sequential addition of step integrals.
            assert math.isclose(value,s["stream_"+name],rel_tol=(2*k+100)*math.ulp(1.)), (k,name)
    print(f"{k} steps, {600*k} profile samples, {4*k} histories, max shell defect {max(errors):.4g}")
    print(f"Sum of absolute adjusted step imbalances / H2 escape {math.fsum(adjusted)/math.fsum(lines):.6g}")


if __name__ == "__main__":
    check(*map(Path,sys.argv[1:]))
