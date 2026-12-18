"""Test the six-face protostar search on nested grids without changing the saved flag."""
import argparse
import json
from itertools import groupby
from math import isnan
from pathlib import Path

from check_cloud_surface import rows, surface_criteria
from check_hd_cycle import f32
from check_inner_start import verify_inputs
from cloud_prefix import file_digest, pinned_provenance
from compare_cloud_forces import R_SUN
from compare_projection_window import save
from force_window import TERMS, saved_frames


def transition(faces,nz,stride):
    """Measure the first sonic transition and the original jump on both sampling scales."""
    native = surface_criteria(faces.__getitem__,nz)
    scaled = surface_criteria(faces.__getitem__,nz,reach=6*stride)
    # The archive covers the inner 36 original shells. Require the
    # transition to be inside this window even without a distance cut.
    wide = surface_criteria(faces.__getitem__,len(faces)+1,reach=len(faces))
    i,j = wide["sub"],wide["sonic"]
    if not 0<i<j or not all(faces[k]["u_cm_s"]<0 for k in range(i,j+1)):
        raise ValueError("Need a complete, continuously infalling transition")
    def speed(k):
        return -faces[k]["u_cm_s"]
    def sound(k):
        return min(faces[k]["cs_inner"],faces[k]["cs_outer"])
    def radius(k):
        return faces[k]["radius_cm"]/R_SUN
    return dict(atomic=int(wide["atomic"]),slow=i,sonic=j,gap=j-i,
                native_edge=native["edge"],scaled_edge=scaled["edge"],wide_edge=wide["edge"],
                slow_Rsun=radius(i),inside_Rsun=radius(j-1),sonic_Rsun=radius(j),
                mach_inside=speed(j-1)/sound(j-1),mach_sonic=speed(j)/sound(j),
                jump_sound=(speed(j)-speed(i))/sound(j),
                max_adjacent_sound=max((speed(k)-speed(k-1))/sound(j) for k in range(i+1,j+1)),
                pressure_over_gravity=-faces[j]["pressure"]/faces[j]["gravity"],
                viscosity_over_gravity=-faces[j]["viscosity"]/faces[j]["gravity"],
                candidate_mass_sun=faces[j-1]["mass_sun"])


def audit(data,nz,stride,start,stop,selected):
    root,table = data/f"cloud{nz}",data/f"table{nz}"
    steps = range(start,stop+1)
    profiles = saved_frames(root,start,stop,precise=True)
    meta = json.loads((root/"export/frames.json").read_bytes())
    series = rows(table/"surface.csv")
    groups = groupby(rows(table/"faces.csv"),lambda r:int(r["step"]))
    history = rows(root/"pin/diagnostics.csv")
    result = []
    grid = None
    for k,obs,diag,(step,t,profile),fr,(idx,group) in zip(
            steps,series,history,profiles,meta["frames"],groups,strict=True):
        scalar = dict(zip(meta["scalars"],fr["s"],strict=True))
        assert k==step==idx==obs["step"]==diag["step"]==scalar["step"]
        assert t==(obs["time_s"],obs["time_lo_s"])==(diag["time_s"],diag["time_lo_s"])
        for key in ("has_protostar","j_surface","R_surface","M_surface","R_accretion_shock",
                    "M_enclosed_shock","Mdot_surface","j_hydrostatic","R_hydrostatic","M_hydrostatic"):
            assert (scalar[key] is None and isnan(diag[key])) or scalar[key]==diag[key],(k,key)
        faces = {}
        for i,r in zip(range(1,36*stride+1),group,strict=True):
            assert r["face"]==i
            for term in TERMS:
                key = "momentum_per_mass" if term=="net" else term
                assert f32(r[key])==profile["mom_"+term][i-1],(k,i,key)
            faces[i]=r
        radii = [r["radius_cm"] for r in faces.values()]
        if grid is None:
            grid = radii
        assert grid==radii and all(b>a for a,b in zip(grid,grid[1:]))
        x = transition(faces,nz,stride)
        assert x["native_edge"]==obs["edge"]==diag["j_surface"]-1
        assert bool(x["native_edge"])==bool(diag["has_protostar"])
        result.append(dict(nz=nz,step=k,time_s=t[0],time_lo_s=t[1],T_K=obs["T"],
                           rho=obs["rho"],xH2=obs["xH2"],core=obs["core"],
                           core_force_rel=obs["max_force_rel"],**x))
    first = next(r["step"] for r in result if r["native_edge"])
    scaled = next(r["step"] for r in result if r["scaled_edge"])
    required = {first-1,first,scaled-1,scaled} if selected else steps
    pinned_provenance(root,root/"pin/prefix.sha256",required)
    assert file_digest(root/"milestones/protostar_criterion.h5")==file_digest(
        root/f"ck/ck_{first:09d}.h5")
    return grid,result


def compare(data,out,selected=False,through=None):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify_inputs(data/"cloud101",data/"cloud137")
    if through is not None and (selected or through<612):
        raise ValueError("Extensions need complete checkpoints through at least step 612")
    r,a = audit(data,101,1,561,through or 604,selected)
    s,b = audit(data,137,2,564,through or 612,selected)
    assert r==s[1::2]
    save(out,a+b)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected",action="store_true",
                        help="Verify HDF5 inputs at both sides of each onset in the compact archive")
    parser.add_argument("--through",type=int,help="Extend both full intervals through this step")
    parser.add_argument("data",type=Path)
    parser.add_argument("out",type=Path)
    compare(**vars(parser.parse_args()))
