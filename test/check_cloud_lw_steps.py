"""Compare the LW endpoint response with checkpoint abundances on fixed spheres."""
import csv
import math
from pathlib import Path
import sys

from check_stream_chemistry import lw_step
from cloud_chemistry import measure
from cloud_prefix import clock, pinned_provenance
from compare_cloud_states import checkpoint_frames


def steps(root,first,last):
    pinned_provenance(root,root/"pin/prefix.sha256",range(first,last+1))
    for f,s,x in checkpoint_frames(root,first,last):
        dt=float(s["dt_s"])
        step=int(s["step"])
        stamp=clock(root/f"ck/ck_{step:09d}.h5",precise=True)
        if stamp!=(step,float(s["t_s"]),dt,float(s["time_lo_s"])):
            raise ValueError("Mismatched timestep or clock")
        rates=[measure(f,s,x,i) for i in range(len(x["rho"]))]
        # Bound the rounding in the explorer denominator. The logs have
        # half spacing at most 2^-20 below 32. The smaller elemental
        # fractions are added, so at most one such factor enters their sum.
        if not all(abs(v)<32 for k in ("logrho","logXH","logXD") for v in f[k]):
            raise ValueError("Re-evaluate log spacing for this range")
        if not all(2**-126<=row["xH2"]<=1 for row in rates):
            raise ValueError("Expected positive normal H₂ fractions")
        result=lw_step(rates,dt)
        values=[dt*abs(r["lw"])/(r["nH_tot"]*r["xH2"]/2) for r in rates]
        if not all(map(math.isfinite,values)) or max(values)!=result["lw_peak_step"]:
            raise ValueError("Invalid frozen net response")
        yield result,values


if __name__=="__main__":
    _,src,first,last=sys.argv
    records=list(steps(Path(src),int(first),int(last)))
    writer=csv.DictWriter(sys.stdout,fieldnames=records[0][0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(r for r,_ in records)
