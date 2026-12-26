"""Compare nested clouds at matched hydrogen density in the first coarse shell."""
from pathlib import Path
import sys

from graded_density_pair import bracket, controls, write_table


def compare(roots, levels):
    base,half,quarter = roots
    second,r = controls(base,half)
    third,_ = controls(base,quarter)
    for n in levels:
        for root,faces in zip(roots,(range(102),second,third),strict=True):
            profile,time,pins = bracket(root,faces[-1],faces,n,central=True)
            if root == base:
                reference = time
            core,adjacent = profile[1:3]
            yield dict(log_nH=n,**pins,r_cm=r[1],delay_s=float(time-reference),
                       adjacent_T=adjacent["T_mass_K"],adjacent_x=adjacent["xH2"],**core)


if __name__ == "__main__":
    rows = list(compare(list(map(Path,sys.argv[1:4])),map(int,sys.argv[5:])))
    with Path(sys.argv[4]).open("x") as stream:
        write_table(stream,rows)
