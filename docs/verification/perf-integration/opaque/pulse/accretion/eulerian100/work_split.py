"""Offline sensitivity only. No state update and no change to Titan."""
import csv
import math
from pathlib import Path
import sys

from force_window import saved_frames
from gravity import audit, G
from profiles import checkpoint


def split(gap, mass, u, cs2):
    """Minimum da² + (dq/cs)² subject to mass*(u*da + dq) = -gap."""
    scale = -gap / (mass * (u*u + cs2))
    return u*scale, cs2*scale


def faces(root, step):
    _, data = checkpoint(root,step,209,("m","r","u","rho"))
    m,r,u,rho = data
    _,_,frame = next(saved_frames(root,step,step))
    # Infer gas sound speed using the same centred velocity as cv_mach.
    def cs2(k):
        return ((u[k]+u[k+1])/(2*frame["cv_mach"][k]))**2
    for j in range(129,136):
        left,right = m[j]-m[j-1],m[j+1]-m[j]
        mass = (left+right)/2
        c2 = (left*cs2(j-1)+right*cs2(j))/(left+right)
        gap = audit(*data,[j])[2]
        da,dq = split(gap,mass,u[j],c2)
        if not math.isclose(mass*(u[j]*da+dq),-gap,rel_tol=1e-12):
            raise ValueError("work split failed")
        yield [step,j+1,u[j]/math.sqrt(c2),-gap/mass,dq,da,da/(G*m[j]/r[j]**2)]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step face Mach_signed heat_only split_heat da_cgs da_over_g".split())
    for step in (7160,7173,7200,7214):
        writer.writerows(faces(Path(sys.argv[1]),step))
