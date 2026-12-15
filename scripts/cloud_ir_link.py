"""Check recorded matched IR stages against independent chord integrals.

python3 -B scripts/cloud_ir_link.py FOLDER > coupling.csv
The stage identity is sequential within one fresh trial, including
failed tests, repeated endpoints and rejected step attempts.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_ir_chords import integrate, power_limits, stages


def check_stage(data, old, link):
    k = int(link["j"])-1
    if not 0<k<len(data):
        raise ValueError("Need at least one interior interface")
    left,right = data[k-1:k+1]
    if not (left["wt"]==0 and all(r["wt"]>0 for r in data[k:-1])):
        raise ValueError("Expected the outermost moment-only face")
    if any(float(link[key])!=right[key] for key in ("id","step","theta","dt")):
        raise ValueError("Unmatched link record")
    gain = float(link["gain"])
    if not gain>=0 or not float(link["minimum"])>=0:
        raise ValueError("Negative boundary intensity")
    # Impose the recorded illumination directly, independent of the
    # incremental sweep used in Julia. Check J, the pressure integral,
    # both face powers and incorporation of the link only on the right.
    peak = 0.
    for zone in range(k,min(len(data),k+2)+1):
        x,y = data[zone-2:zone]
        press = []
        pin,pout,mean,_ = integrate(data,old,zone,0,boundary=(k+1,gain),pressure=press)
        inc = float(link["increment"]) if zone==k+1 else 0.
        # In an isotropic bath the net face flux can vanish. Compare
        # against the sum of hemisphere scales, including background.
        face = 4*math.pi*y["r"]**2*mean
        shift = (pout-y["lab_c"]-pin+x["lab_c"])/y["V"]/(y["chi"]+1/y["h"])
        delta = [(pin-x["ray_c"]-inc)/face,(pout-y["ray_c"])/face,
                 (y["J"]-mean)/mean,math.fsum(press)/mean-y["f"],(shift-y["shift"])/mean]
        if not all(map(math.isfinite,delta)):
            raise ValueError("Nonfinite angular comparison")
        peak = max(peak,*map(abs,delta))
    # These are diagnostic roundoff checks on the near-transition
    # integrals. They do not participate in timestep or solver decisions.
    if peak>1e-12:
        raise ValueError(f"Inconsistent angular record {link['id']}, gap {peak}")
    scale = 4*math.pi*left["r"]**2*left["J"]
    gap = abs(float(link["gap"]))/scale
    if not gap<1e-12:
        raise ValueError(f"Unresolved pressure work at {link['id']}")
    limits = [power_limits(data,old,z+1) for z in range(len(data))]
    def ratio(which):
        name = which+"_limit_c"
        if not all(b[name]>0 for b in limits):
            raise ValueError("Nonpositive upper limit")
        return [x["lab_c"]/b[name] for b,x in zip(limits,data,strict=True)]
    native = ratio("native")
    continuous = ratio("continuous")
    ratios = list(map(max,native,continuous))
    if not all(map(math.isfinite,ratios)):
        raise ValueError("Nonfinite power ratio")
    return dict(id=int(link["id"]),step=int(link["step"]),dt=right["dt"],theta=right["theta"],
                ok=right["ok"],bad=right["bad"],zone=k+1,gain=gain,
                incident_c=left["lab_c"],unadjusted_c=left["ray_c"],
                ray_out_c=right["ray_c"],lab_out_c=right["lab_c"],
                mean=right["J"],shift=right["shift"],energy=right["E"],end_E=right["end_E"],
                f=right["f"],lab_gap=gap,ray_error=peak,
                native=native[k],continuous=continuous[k],
                peak_zone=ratios.index(max(ratios))+1,peak_ratio=max(ratios),
                violations=sum(q>1 for q in ratios))


def check(folder):
    with (folder/"link.csv").open() as stream:
        for (i,data,old),link in zip(stages(folder),csv.DictReader(stream),strict=True):
            if i!=int(link["id"]):
                raise ValueError("Stage index mismatch")
            yield check_stage(data,old,link)


if __name__=="__main__":
    writer = None
    for rec in check(Path(sys.argv[1])):
        if writer is None:
            writer = csv.DictWriter(sys.stdout,fieldnames=rec,lineterminator="\n")
            writer.writeheader()
        writer.writerow(rec)
    if writer is None:
        raise ValueError("No stage records")
