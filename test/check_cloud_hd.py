"""Print checkpoint abundances and the first density peak at explorer precision."""
import argparse
import csv
import math
from pathlib import Path
import struct
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_prefix import pinned_provenance
from compare_cloud_states import read


def reference(root,pin,steps):
    pinned_provenance(root,pin,steps)
    for k in steps:
        _,clock,s = read(root/"ck"/f"ck_{k:09d}.h5",precise=True,include_h2=False)
        logs = [struct.unpack("<f",struct.pack("<f",math.log10(d)))[0] for d in s["rho"]]
        peak = logs.index(max(logs))+1
        for i,(hd,h2) in enumerate(zip(s["x_chem_6"],s["x_chem_2"],strict=True),1):
            if not (0 <= hd <= 1 and 0 <= h2 <= 1):
                raise ValueError("Invalid molecular fractions")
            yield dict(step=k,time_s=clock[0],time_lo_s=clock[1],zone=i,peak_zone=peak,
                       xHD=hd,xH2=h2,ratio=hd/h2 if h2 else None)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("pin",type=Path)
    parser.add_argument("steps",type=int,nargs="+")
    rows = list(reference(**vars(parser.parse_args())))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
