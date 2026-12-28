"""Compare the falling optical pulse with free propagation on the saved grid."""
from math import fsum, pi
from pathlib import Path
import sys

from compare import file_digest, read, write
from force_window import saved_frames
from phase import records, TFF
from vacuum import C, LSUN, drive, times

FIRST, LAST = 4745, 4840


def falling(rows,field,threshold):
    """Return a linear crossing plus the interval containing the crossing."""
    crossings = [(a,b) for a,b in zip(rows,rows[1:]) if a[field]>threshold>=b[field]]
    if len(crossings)!=1:
        raise ValueError(f"Expected one falling crossing for {field}, found {len(crossings)}")
    a,b = crossings[0]
    fraction = (a[field]-threshold)/(a[field]-b[field])
    return (a["seconds"]+fraction*(b["seconds"]-a["seconds"]),a["seconds"],b["seconds"])


def measure(root,out):
    curves = []
    first = None
    for r,(_,_,frame) in zip(records(root,FIRST,LAST),saved_frames(root,FIRST,LAST),strict=True):
        step = r["step"]
        path = root/"ck"/f"ck_{step:09d}.h5"
        cfg,t,s = read(path,precise=True,include_h2=False)
        if first is None:
            first,config = s,cfg
        if r["clock"]!=t or s["r"]!=first["r"] or cfg!=config:
            raise ValueError("Mismatched trajectory")
        def light(k):
            return 4*pi*s["r"][k]**2*s["F_2"][k]/LSUN
        k = r["zone"]
        width = s["r"][k]-s["r"][k-1]
        row = dict(step=step,seconds=r["elapsed"],dt_s=r["dt"],shock=r["k"],
                   family=r["family"][0],component=r["family"][1],k=k,
                   L125=light(125),L162=light(162),L169=light(169),
                   T119=s["T"][118],H2_119=s["x_chem_2"][118],
                   T162=s["T"][161],H2_162=s["x_chem_2"][161],cross_s="",tau="",eddington="",sha256=file_digest(path))
        if r["family"]==("E","2"):
            row.update(cross_s=width/C,tau=10**frame["logkap_2"][k-1]*s["rho"][k-1]*width,
                       eddington=frame["f_2"][k-1])
        curves.append(row)
    grid = first["r"][162:170]
    flight = fsum(times(grid,True))
    driven = list(drive(grid,first["E_2"][162:169],curves))
    delays = []
    for fraction in (0.5,0.6,0.75):
        threshold = fraction*max(r["L162"] for r in curves)
        t,a,b = falling(curves,"L162",threshold)
        for name in ("observed","outer","mean","delayed"):
            arrival,lo,hi = falling(driven,name,threshold)
            delays.append(dict(fraction=fraction,threshold_Lsun=threshold,method=name,
                               inlet_s=t,outlet_s=arrival,lag_s=arrival-t,
                               lag_lo_s=lo-b,lag_hi_s=hi-a,flight_s=flight,
                               lag_over_flight=(arrival-t)/flight,lag_over_tff=(arrival-t)/TFF))
    write(out/"flight.csv",delays)
    write(out/"driven.csv",driven)
    write(out/"history.csv",curves)


if __name__=="__main__":
    measure(*map(Path,sys.argv[1:]))
