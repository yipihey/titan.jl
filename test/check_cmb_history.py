"""Check whether a CMB floor would alter saved gas or group-mean IR endpoints."""
from hashlib import sha256
from math import fsum
from pathlib import Path
import sys
import tomllib

from check_hot_background import A_RAD, C, YEAR
from cloud_prefix import history
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, checkpoint_config
from compare_projection_window import save
from refinement_cost import stamp


def inspect(root, last):
    cfg = tomllib.loads((root/"config.toml").read_text())
    bc = tomllib.loads((root/"boundary.toml").read_text())
    rad = cfg["radiation"]
    t = rad["t_cmb"]
    check(t==bc["T_rad_outer"]==54.5 and rad["outer_bc"]==bc["rad_outer"]=="cmb" and
          rad["transient_ir"] and rad["matched_ir"] and rad["edges_ev"][:2]==[0.7551,11.2],
          "Expected the 54.5 K cloud with the full bath in IR to machine precision")
    bath = A_RAD*t**4
    _, records = history(root/"diagnostics.csv", ((s,None) for s in range(last+1)))
    for step, rec in enumerate(records):
        path = checkpoint(root,step)
        raw,clock,s = read(path,precise=True)
        check(clock==stamp(rec,"time") and checkpoint_config(raw)==cfg, "Changed clock or configuration")
        contrast = [fsum((hi,-bath,lo))/bath for hi,lo in zip(s["E_1"],s["ir_lo"],strict=True)]
        check(len(contrast)==len(s["T"]) and s["r"][0]==0, "Unexpected geometry")
        if not step:
            check(all(v==0 for v in contrast), "Nonzero initial contrast")
        yield dict(step=step,years=fsum(clock)/YEAR,crossing_yr=s["r"][-1]/C/YEAR,
                   min_K=min(s["T"]),min_excess=min(contrast),outer_excess=contrast[-1],
                   gas_below=sum(a<t for a in s["T"]),ir_below=sum(a<0 for a in contrast),
                   sha256=sha256(path.read_bytes()).hexdigest())


if __name__=="__main__":
    save(Path(sys.argv[3]),list(inspect(Path(sys.argv[1]),int(sys.argv[2]))))
