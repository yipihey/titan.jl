"""Compare two routes to HD equilibrium in the hot gas of Run 110."""
from math import exp
from pathlib import Path
import sys

from cloud_chemistry import measure
from compare_cloud_states import checkpoint_frames
from graded_crossing import write
from phase import records


def ratios(T):
    # Zero-rate ratios nHD nH/(nD nH2), from PrimordialNet at f441d875.
    # The common partition term cancels in K_H2/K_HD. Assume ungated atoms.
    if not T > 2112:
        raise ValueError("Expected the extrapolated high-temperature branch")
    dissociation = exp((4.51383-4.478007)*1.602176634e-12/(1.380649e-16*T))
    exchange = 3.17e-10*exp(-5207/T)/(5.25e-11*exp(-4430/T+173900/T**2))
    return dissociation, exchange


def window(root,first,last,zone):
    k = zone-1
    for r,(frame,step,state) in zip(records(root,first,last),
                                   checkpoint_frames(root,first,last),strict=True):
        m = measure(frame,step,state,k)
        if r["step"] != m["step"]:
            raise ValueError("Unpaired profiles")
        x,dp,hd = (state[f"x_chem_{j}"][k] for j in (2,5,6))
        h = 1-state["x_chem_1"][k]-x-state["Y_nuc_2"][k]/state["Y_nuc_1"][k]*hd
        diss,ex = ratios(m["T_K"])
        yield dict(**m,seconds=r["elapsed"],dt_s=r["dt"],family=r["family"][0],
                   component=r["family"][1],peak_zone=r["zone"],wall_s=r["wall"],
                   transfers=r["transfers"],three_body_ratio=diss,exchange_ratio=ex,
                   state_ratio=hd*h/((1-dp-hd)*0.5*x))


if __name__ == "__main__":
    root,out = map(Path,sys.argv[1:])
    for a,b,z in ((4784,4812,119),(4890,4916,120)):
        write(out/f"chem{z}.csv",list(window(root,a,b,z)))
