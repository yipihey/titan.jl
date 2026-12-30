"""Compression and mechanical loss at the Eulerian spacing transition."""
import csv
import math
from pathlib import Path
import sys

from cold import terms
from force_window import saved_frames
from profiles import checkpoint


def sample(root, step):
    _, data = checkpoint(root, step, 209, ("m","r","u","rho","T"))
    frame = next(saved_frames(root,step,step))[2]
    yield from evaluate(data,frame,step)


def evaluate(data, frame, step, zones=range(141,147)):
    for j in zones:
        g,k,v,div,_ = terms(data[:4],j)
        mean = (data[2][j]+data[2][j+1])/2
        mach = frame["cv_mach"][j]
        if not (mach>0 and div<0 and math.isclose(mean,frame["u"][j]*1e5,rel_tol=1e-6)):
            raise ValueError("expected resolved compressing inflow")
        # Primordial coupled residual uses cs² = 5 Pgas / (3 rho).
        compression = -.6*(mean/mach)**2*div
        yield step,j+1,data[4][j],g,k,v,compression,-(g+k)/compression


if __name__ == "__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step zone T_K gravity kinetic viscosity compression drain".split())
    for step in map(int,sys.argv[2:]):
        for row in sample(Path(sys.argv[1]),step):
            writer.writerow([f"{x:.10g}" for x in row])
