"""Validate the scalar H₂ sign brackets and the first surface crossing."""
import csv
import math
from pathlib import Path
import struct
import sys


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def surface(folder, diagnostics):
    checkpoints = {int(float(r["step"])):r for r in rows(diagnostics)}
    samples = rows(folder/"surface.csv")
    full = samples[0]
    step = int(full["step"])
    assert float(checkpoints[step-1]["has_protostar"]) == 0
    assert float(checkpoints[step]["has_protostar"]) == 1
    for key in ("j_hydrostatic","j_surface","M_surface","R_surface","R_accretion_shock","Mdot_surface"):
        assert float(full[key]) == float(checkpoints[step][key])
    for s,r,c in zip(samples,rows(folder/"substeps.csv"),rows(folder/"convection.csv"),strict=True):
        assert (s["step"],s["bins"],s["i"]) == (r["step"],r["bins"],r["bin"]) == (c["step"],c["bins"],c["bin"])
        assert (s["time"],s["time_lo"],s["dt"]) == (r["time_s"],r["time_lo_s"],r["dt_used"])
        # Only applicable to the first crossing, in this density range.
        assert 1e-4 <= float(r["rho"]) < 1e-3
        formed = float(c["final_x"]) < .25
        assert s["has_protostar"] == str(formed).lower()
        if formed:
            assert float(s["R_accretion_shock"]) > float(s["R_surface"]) > 0
            assert int(s["j_surface"]) > int(s["j_hydrostatic"]) > 1
        if (s["time"],s["time_lo"]) == (full["time"],full["time_lo"]):
            assert s["j_surface"] == full["j_surface"]


def bits(x):
    return struct.unpack(">Q",struct.pack(">d",x))[0]


def check(folder):
    flow = rows(folder/"convection.csv")[0]
    assert flow["bins"] == flow["bin"] == "1"
    for row,r,key in zip(rows(folder/"bracket.csv"),rows(folder/"rows.csv")[:2],
                         ("stage_x","final_x"),strict=True):
        assert all(row[k] == r[k] for k in ("step","theta","h","weight","tracer"))
        x,xlo,xhi = (float(row[k]) for k in ("base","xlo","xhi"))
        assert 0 < xlo <= xhi < 1 and x == float(flow[key])
        assert bits(xlo)-bits(x) == int(row["lo"])
        assert bits(xhi)-bits(x) == int(row["hi"])
        assert xhi == math.nextafter(xlo,1.) or xhi == xlo == x
        assert float(row["flo"]) <= 0 <= float(row["fhi"])
        factor = float(r["weight"])*float(r["h"])/float(flow["final_g"])
        yield dict(step=r["step"],theta=r["theta"],x=x,
                   shift_lo=xlo-x,shift_hi=xhi-x,
                   **{k+"_x":factor*float(row[k]) for k in ("tracer","down","up","flo","fhi")})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    root = Path(sys.argv[1])
    surface(root/"332",root.parent/"diagnostics.csv")
    samples = [row for k in sys.argv[2:] for row in check(root/k)]
    writer = csv.DictWriter(sys.stdout,fieldnames=samples[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(samples)
