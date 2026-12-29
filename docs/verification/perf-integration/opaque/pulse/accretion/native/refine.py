"""Compare timestep tolerances with identical screening at a common clock."""
from pathlib import Path
import math
import sys
from check import ck, rows, identical, write
from compare_cloud_states import read, checkpoint_config, check_control


def audit(base, hold=False):
    parent = ck(base/"archive_screened",5703)
    ref = None
    labels = ("0.00001953125","0.000078125","0.0003125","0.00125","0.005","0.02")
    if hold:
        labels += ("hold",)
    for label in labels:
        root = base/("archive_screened" if label=="0.0003125" else "tol-"+label)
        if label=="hold":
            root = base/"hold"
        identical(parent,ck(root,5703))
        work = rows(root,"solver")
        assert [int(r["step"]) for r in work]==list(range(5704,5704+len(work)))
        assert abs(math.fsum(float(r["dt_s"]) for r in work)-161000)<1e-8
        config,clock,data = read(ck(root,5703+len(work)),precise=True)
        cfg = checkpoint_config(config)
        tol = 0.0003125 if label=="hold" else float(label)
        assert cfg["solver"]["dterr_rtol"]==tol and cfg["solver"]["h2_opaque_core"]
        assert clock==(136594583828000.,0.)
        if ref is None:
            ref,control=data,cfg
        else:
            check_control(cfg,control)
        assert data["r"]==ref["r"]
        def total(key):
            return sum(int(r[key]) for r in work)
        def error(key,index):
            return data[key][index]/ref[key][index]-1
        def relative_sup(key):
            diff = (abs(x-y) for x,y in zip(data[key],ref[key],strict=True))
            return max(diff)/max(map(abs,ref[key]))
        yield dict(run=root.name,rtol=tol,steps=len(work),rejected_error=total("rejected_error"),
                   rejected_newton=total("rejected_newton"),gmres=total("gmres"),
                   transfers=total("h2_transfers"),wall_s=math.fsum(float(r["wall_s"]) for r in work),
                   T124_K=data["T"][123],xH2_124=data["x_chem_2"][123],
                   T124_rel=error("T",123),xH2_124_rel=error("x_chem_2",123),
                   outer_F2_124_rel=error("F_2",124),F2_sup=relative_sup("F_2"),
                   T_sup=relative_sup("T"),xH2_sup=relative_sup("x_chem_2"))


if __name__=="__main__":
    write(Path(sys.argv[2]),list(audit(Path(sys.argv[1]),hold=sys.argv[3:]==["--hold"])))
