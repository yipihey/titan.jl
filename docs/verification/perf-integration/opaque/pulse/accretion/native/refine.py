"""Compare timestep tolerances with identical screening at a common clock."""
from pathlib import Path
import math
import argparse
from check import ck, rows, identical, write
from compare_cloud_states import read, checkpoint_config, check_control


def audit(base, hold=False, trials=()):
    parent = ck(base/"archive_screened",5703)
    ref = None
    baseline = 0.0003125
    runs = [(base/("tol-"+t), float(t)) for t in
            ("0.00001953125","0.000078125","0.00125","0.005","0.02")]
    runs.insert(2,(base/"archive_screened",baseline))
    if hold:
        runs.append((base/"hold",baseline))
    runs.extend((path,baseline) for path in trials)
    if len({path.name for path,_ in runs}) != len(runs):
        raise ValueError("Each trial needs a distinct directory name")
    for root,tol in runs:
        identical(parent,ck(root,5703))
        work = rows(root,"solver")
        assert [int(r["step"]) for r in work]==list(range(5704,5704+len(work)))
        assert abs(math.fsum(float(r["dt_s"]) for r in work)-161000)<1e-8
        config,clock,data = read(ck(root,5703+len(work)),precise=True)
        cfg = checkpoint_config(config)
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--hold",action="store_true")
    parser.add_argument("--trial",action="append",type=Path,default=[],
                        help="Additional screened run with baseline tolerance")
    args=parser.parse_args()
    write(args.output,list(audit(args.base,args.hold,args.trial)))
