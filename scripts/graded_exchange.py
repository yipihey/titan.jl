"""Test the neutral HD cycle and check rates against the archived binary profiles."""
import csv
from itertools import groupby
from math import frexp, fsum, isfinite, ldexp, log
from pathlib import Path
import struct
import sys

from cloud_chemistry import CHANNELS,rate
from force_window import saved_frames
from graded_ledger import read


def encoded(x):
    frac,power = frexp(x)
    return ldexp(struct.unpack("<f",struct.pack("<f",frac))[0],power)


def check(rows,frame):
    if [r["k"] for r in rows]!=list(range(1,len(frame["logT"])+1)):
        raise ValueError("Incomplete profile")
    for i,r in enumerate(rows):
        if (not all(map(isfinite,r.values())) or min(r[k] for k in ("q","q3","guard","qex","v"))<=0 or
            encoded(r["h2_3b"])!=rate(frame,"neutral",i) or
            encoded(-r["nx"]-r["fr"])!=rate(frame,"hd",i)):
            raise ValueError(f"Invalid cycle or different saved rates at shell {i+1}")
    i = max(range(len(rows)),key=lambda j:abs(rows[j]["nx"]*rows[j]["v"]))
    r = rows[i]
    net = rate(frame,"net",i)
    gross = fsum(abs(rate(frame,key,i)) for key in CHANNELS)
    return dict(**r,log_cycle=log(r["qex"]/(r["q3"]*r["guard"])),
                net=net,gross=gross,net_fraction=abs(net)/gross if gross else None)


def summary(root,folder):
    for step,group in groupby(read(folder/"zones.csv"),key=lambda r:int(r["step"])):
        (_,_,frame), = saved_frames(root,step,step)
        yield check(list(group),frame)


if __name__=="__main__":
    rows = list(summary(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
