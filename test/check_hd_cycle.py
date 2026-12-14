"""Audit the fixed-background cycle against the Run 56 chemistry export."""
import csv
import math
from pathlib import Path
import struct
import sys


def f32(value):
    return struct.unpack("f",struct.pack("f",value))[0]


def check(cycle,central):
    with cycle.open() as f, central.open() as g:
        pairs = list(zip(csv.DictReader(f),csv.DictReader(g),strict=True))
    assert len(pairs)>=31  # at least the original interval 170 through 200
    for k,(entry,sample) in enumerate(pairs,170):
        assert int(entry["step"])==int(sample["step"])==k
        r = {key:float(v) for key,v in entry.items()}
        assert r["time_s"]==float(sample["time_s"]) and r["T"]==float(sample["T_K"])
        for key,value in (("hd",-r["exchange"]),("neutral",r["h2_three"]),("net",r["h2_net"])):
            assert f32(value)==float(sample[key]), (k,key,value,sample[key])
        # The database uses a common prefactor for H₂ and HD. The required
        # exchange ratio therefore follows from the binding energies alone.
        expected = math.exp((4.51383-4.478007)*1.602176634e-12/(1.380649e-16*r["T"]))
        assert f32(r["required"])==f32(expected)
        # Independently eliminate D using conservation of D + HD. Compute
        # the stationary current from the association pair, which has much
        # smaller opposing terms than the exchange pair.
        e,f,a,b = (r[key] for key in ("e","f","a","b"))
        z = r["ratio"]
        for label,x,y,v in (("steady",e,f,b),("rev",e,f*z,b),
                            ("fwd",e/z,f,b),("assoc",e,f,b/z)):
            pool = r["nD"]+r["nHD"]
            d = pool / (1 + (x+a)/(y+v))
            hd = pool-d
            assert f32(hd)==f32(r[label+"_hd"])
            assert f32(v*hd-a*d)==f32(r[label+"_current"])
    print(f"Matched {len(pairs)} central samples and {4*len(pairs)} stationary solutions at Float32 precision")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check(*map(Path,sys.argv[1:]))
