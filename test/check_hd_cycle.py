"""Audit the fixed-background cycle against a matching chemistry export."""
import argparse
import csv
from decimal import Decimal, localcontext
import math
from pathlib import Path
import struct


def f32(value):
    return struct.unpack("f",struct.pack("f",value))[0]


def check(cycle,central,first=170,last=None):
    with cycle.open() as f, central.open() as g:
        check_rows(csv.DictReader(f),csv.DictReader(g),first,last)


def check_rows(cycle,central,first,last):
    pairs = list(zip(cycle,central,strict=True))
    if last is None:
        assert len(pairs)>=31  # original interval 170 through at least 200
    else:
        assert last>=first and len(pairs)==last-first+1
    for k,(entry,sample) in enumerate(pairs,first):
        check_sample(entry,sample,k)
    print(f"Matched {len(pairs)} central samples and {4*len(pairs)} stationary solutions at Float32 precision")


def check_sample(entry,sample,k):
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
    # Hold the solver's binary64 inputs fixed. In the dense cloud even
    # the association pair cancels by nine digits (Run 101, 440, zone 71).
    # Two binary64 significands plus the lost digits fit in 50 digits.
    with localcontext() as ctx:
        ctx.prec = 50
        pool = Decimal(r["nD"]+r["nHD"])
        A = Decimal(a)
        for label,x,y,v in (("steady",e,f,b),("rev",e,f*z,b),
                            ("fwd",e/z,f,b),("assoc",e,f,b/z)):
            X,Y,V = map(Decimal,(x,y,v))
            d = pool / (1 + (X+A)/(Y+V))
            hd = pool-d
            assert f32(float(hd))==f32(r[label+"_hd"])
            assert f32(float(V*hd-A*d))==f32(r[label+"_current"]), (k,label)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cycle",type=Path)
    parser.add_argument("central",type=Path)
    parser.add_argument("interval",nargs="*",type=int,metavar="STEP")
    args = parser.parse_args()
    if len(args.interval) not in (0,2):
        parser.error("Specify both FIRST and LAST step or neither")
    check(args.cycle,args.central,*args.interval)
