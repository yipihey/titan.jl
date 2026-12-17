"""Compare solver work, conservation and profiles at the two-word clock of step 635."""
import math
from decimal import localcontext
from pathlib import Path
import sys

from check_native_surface_window import solution
from cloud_ray_balance import balance, history, ray_grid, read
from compare_cloud_states import compare
from compare_projection_window import records, save


def totals(name, steps, radiation, energy):
    assert len(steps)==len(radiation)==len(energy)
    for s,r,e in zip(steps,radiation,energy,strict=True):
        assert int(s["step"])==int(r["step"])==int(e["step"])
        assert float(s["dt_s"])==float(r["dt_s"])>0
    return dict(method=name,steps=len(steps),gmres=sum(int(s["gmres"]) for s in steps),
                retries=sum(int(s["retries"]) if "retries" in s else
                            int(s["rejected_newton"])+int(s["rejected_error"]) for s in steps),
                radiation_abs_erg=math.fsum(float(r["absolute_erg"]) for r in radiation),
                peak_shell_ratio=max(float(r["relative"]) for r in radiation),
                imbalance_abs_erg=math.fsum(abs(float(e["imbalance"])) for e in energy),
                escaped_erg=math.fsum(float(e["h2_escaped_erg"]) for e in energy))


def angles(name, grid, path, step, stage):
    initial,radii,bath,shells=grid
    cfg,_,state=read(path,precise=True)
    assert cfg==initial and state["r"]==radii
    error=balance(bath,shells,history(path,len(shells)),state["E_1"],state["ir_lo"])
    return dict(method=name,step=step,stage=stage,**error)


def check(d, out):
    root=d/"r96"
    grid=ray_grid(root/"ck/ck_000000000.h5")
    angular=[angles("original", grid, root/f"ck/ck_{n:09d}.h5", n, "step") for n in (633,634,635)]
    def reference(name):
        rows=[r for r in records(root/"pin"/name) if 633<int(r["step"])<=635]
        assert [int(r["step"]) for r in rows]==[634,635]
        return rows
    work=[totals("original",reference("solver.csv"),reference("radiation_budget.csv"),
                 reference("conservation.csv"))]
    files={"original":root/"ck/ck_000000635.h5"}
    windows=[]
    for name, directory, bins, free in (("other","all",1,True),("ir","ir",1,True),
                                        ("recovery","recovery",1,True),
                                        ("half","refined",1,False),("quarter","refined",2,False)):
        trial=d/directory/f"bins-{bins}"
        checked=solution(root,trial,633,635,bins,control=False,final_only=free)
        windows.extend(dict(method=name,**row) for row in checked)
        steps=list(records(trial/"steps.csv"))
        for s in steps:
            for stage in ("mid","step"):
                n=int(s["step"])
                angular.append(angles(name,grid,trial/f"{stage}-{n}.h5",n,stage))
        assert len(steps)==sum(r["accepted"] for r in checked)
        assert checked[-1]["reference"]==635
        files[name]=trial/f"step-{steps[-1]['step']}.h5"
        work.append(totals(name,steps,list(records(trial/"radiation_budget.csv")),
                           list(records(trial/"conservation.csv"))))
    profiles=[]
    for a,b in (("original","other"),("original","ir"),("original","half"),("ir","recovery"),
                ("ir","half"),("half","quarter")):
        profiles.extend(dict(base=a,trial=b,**row) for row in compare(files[a],files[b]))
    out.mkdir()
    for name,rows in (("windows",windows),("cost",work),("profiles",profiles),("angles",angular)):
        save(out/f"{name}.csv",rows)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    with localcontext() as ctx:
        ctx.prec=64
        check(*map(Path,sys.argv[1:]))
