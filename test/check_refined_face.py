"""Compare stage-integrated H₂ losses with heat transport for two adjacent shells.

python3 -B test/check_refined_face.py RUN REFINEMENT BALANCE FACE OUTPUT
"""
import math
from pathlib import Path
import sys

from check_refined_balance import rows, check_terms
from check_radiation_trace import save
from compare_cloud_states import read
from refinement_face import stages


def paired(root,refine,balance,face):
    step = int(next(rows(refine/"stage-energy.csv"))["step"])
    nz = len(read(root/"ck"/f"ck_{step:09d}.h5")[2]["T"])
    powers = iter(stages(root,refine,face))
    cells = iter(rows(balance/"shells.csv"))
    heat = iter(rows(refine/"shells.csv"))
    substeps = rows(refine/"stage-energy.csv")
    terms = rows(balance/"terms.csv")
    for t,s in zip(terms,substeps,strict=True):
        if any(t[key]!=s[key] for key in ("step","bins","seq","dt_used","imbalance","held_erg","escaped_erg")):
            raise ValueError("Different solver stage")
        tr,end = next(powers),next(powers)
        chunk = [next(cells) for _ in range(nz)]
        check_terms(t,chunk,nz=nz)
        for c in chunk:
            h = next(heat)
            if (h["step"],h["bins"],h["shell"],h["outer_cm"],h["final_T"])!=(
                    c["step"],c["bins"],c["k"],c["r_cm"],c["T_K"]):
                raise ValueError("Heat history differs from energy reconstruction")
            k = int(c["k"])
            if k not in (face,face+1):
                continue
            key = {name:int(t[name]) for name in ("step","bins","seq")}
            if any(p[name]!=v for p in (tr,end) for name,v in key.items()):
                raise ValueError("Wrong pair of stages")
            yield dict(**key,shell=k,start_K=h["initial_T"],end_K=c["T_K"],
                       across_face_erg=math.fsum(p["transferred_erg"] for p in (tr,end)),
                       net_convection_erg=h["heat_erg"],line_loss_erg=c["tr_line"]+c["bdf_line"],
                       gas_residual_erg=c["tr_gas"]+c["bdf_gas"])
    if any(next(it,None) is not None for it in (powers,cells,heat)):
        raise ValueError("Trailing profiles")


if __name__=="__main__":
    run,refine,balance,face,out = sys.argv[1:]
    save(Path(out),list(paired(Path(run),Path(refine),Path(balance),int(face))))
