"""Collect native fixed-aperture accretion histories on two nested z19 grids."""
import csv
from math import fsum
from pathlib import Path
import sys
import tomllib

from abn02_density import M_SUN
from check_supported_grid import support_pair
from cloud_prefix import collect, publish
from cloud_spectrum import check
from compare_cloud_forces import R_SUN, check_gravity, snapshot, through_radius
from compare_projection_window import save


def collect_apertures(root, initial, indices, start, stop, faces, pin):
    history = collect(root,stop)
    publish(pin,history,True)
    diag = list(csv.DictReader(history["diagnostics.csv"].decode().splitlines()))
    halo = tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    grid = initial.state["r"]
    for step in range(start,stop+1):
        q = snapshot(root,step)
        d = diag[step]
        check(q.config==initial.config and q.state["r"]==grid,"Changed mesh or configuration")
        check((q.time,q.time_lo,q.state["T"][0])==
              tuple(float(d[k]) for k in ("time_s","time_lo_s","T_c")),"Diagnostic mismatch")
        check_gravity(q,halo)
        for face in faces:
            j = indices[face]
            terms = through_radius(q,j)
            # A net force can hide offsetting positive and negative contributions.
            # Take absolute values before adding the dual face moments as well.
            static = []
            for k in range(j):
                w = grid[k+1]*(q.mass[k]+(q.mass[k+1] if k+1<j else 0.))/2
                static.append(w*fsum(q.frame["mom_"+v][k] for v in ("gravity","pressure","radiation")))
            scale = terms["gravity_magnitude_erg"]
            yield dict(step=step,face=face,native=j,r_Rsun=grid[j]/R_SUN,
                       time_s=q.time,time_lo_s=q.time_lo,T_c=q.state["T"][0],
                       enclosed=terms.pop("mass_g")/M_SUN,
                       static=fsum(static)/scale,static_abs=fsum(map(abs,static))/scale,**terms)


def capture(base,fine,out,start,stop1,stop2,first,last):
    check(0<start<min(stop1,stop2),"Invalid interval")
    (x,y,index),_ = support_pair(base,0,fine,0,bisect_log=35)
    check(0<first<=last<len(x.mass) and index[1]==2,"Invalid apertures")
    faces = range(first,last+1)
    out.mkdir()
    for name,root,q,grid,stop in (("base",base,x,range(len(index)),stop1),("fine",fine,y,index,stop2)):
        save(out/(name+".csv"),collect_apertures(root,q,grid,start,stop,faces,out/name))
        print(name,start,stop,flush=True)


if __name__=="__main__":
    capture(*map(Path,sys.argv[1:4]),*map(int,sys.argv[4:]))
