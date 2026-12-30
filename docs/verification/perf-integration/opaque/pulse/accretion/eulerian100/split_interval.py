"""Validate the two archived histories and bracket events by compensated clock."""
import csv
import math
import sys
import tomllib
from bisect import bisect_left
from pathlib import Path
from subprocess import run

from check_cloud_export import check, window
from cloud_prefix import file_digest
from force_window import saved_frames
from compare_cloud_states import read
from refinement_cost import remaining

FIRST = 7160
INITIAL = "5bdea4229eedfd61075b7dd56b441e7d614f4236efeea4f33727aa5fd13602c3"
TARGET = (136594683332000.,0.)


def ck(root, step):
    return root / "ck" / f"ck_{step:09d}.h5"


def validate(ref, trial):
    def config(root):
        return tomllib.loads((root / "config.toml").read_text())
    a,b = config(ref), config(trial)
    if not b["hydro"].pop("split_gravity_work") or a != b:
        raise ValueError("unexpected differences in configurations")
    if (file_digest(ck(ref,FIRST)) != INITIAL or
            (ref/"boundary.toml").read_bytes() != (trial/"boundary.toml").read_bytes()):
        raise ValueError("unexpected parent or boundary")
    for group in ("/state","/controller","/meta"):
        run(["h5diff","-q",ck(ref,FIRST),ck(trial,FIRST),group,group],check=True)


def history(root,label,last,first=FIRST,*,extra_ir=False):
    _,start,initial = read(ck(root,first),precise=True)
    frames = saved_frames(root,first,last)
    def record(step,t,d,diag,dt):
        frame_step, _, frame = next(frames)
        if frame_step!=step or not math.isclose(10**frame["logT"][128], d["T"][128],rel_tol=1e-6):
            raise ValueError("mismatched opacity frame")
        def power(face,group):
            return 4*math.pi*d["r"][face]**2*d[f"F_{group}"][face]/3.828e33
        chi = 10**frame["logkap_1"][128]
        if d["r"] != initial["r"]:
            raise ValueError("grid changed")
        i = min(range(len(d["T"])),key=d["T"].__getitem__)
        j = min(range(len(d["u"])),key=d["u"].__getitem__)
        row = dict(run=label,step=step,elapsed_s=remaining(start,t),dt_s=dt,
                    Tmin_K=d["T"][i],zone_min=i+1,Tc_K=d["T"][0],
                    T131_K=d["T"][130],T132_K=d["T"][131],T133_K=d["T"][132],
                    T134_K=d["T"][133],xH2_131=d["x_chem_2"][130],
                    E131=d["E_1"][130],E133=d["E_1"][132],
                    L131_in=power(130,1),Lopt131_in=power(130,2),
                    Lrad131_in=math.fsum(power(130,g) for g in range(1,7)),
                    LIR156_in=power(155,1),T129_K=d["T"][128],xHp129=d["x_chem_1"][128],
                    chi129=chi,tau129=chi*d["rho"][128]*(d["r"][129]-d["r"][128]),
                    peak_face=j+1,u_peak_kms=d["u"][j]/1e5,M_peak=d["m"][j]/1.98847e33,
                    M_surface=float(diag["M_surface"]),R_surface=float(diag["R_surface"]),
                    sha256=file_digest(ck(root,step)))
        if extra_ir:
            row.update(E130=d["E_1"][129],L130_in=power(129,1),L132_in=power(131,1))
        return row
    curve = [record(first,start,initial,window(root/"diagnostics.csv",first,first)[first],0.)]
    previous = start
    for step,t,data,diag,solver in check(root,first+1,last):
        dt = remaining(previous,t)
        if dt<=0 or not math.isclose(dt,float(solver["dt_s"]),rel_tol=1e-14):
            raise ValueError("clock mismatch")
        curve.append(record(step,t,data,diag,dt))
        previous = t
    return curve


def brackets(ref,trial):
    times = [x["elapsed_s"] for x in trial]
    for row in ref[1:]:
        j = bisect_left(times,row["elapsed_s"])
        if j==len(times):
            break
        a,b = trial[j-1:j+1]
        for key in ("T133_K","Tmin_K","E131","L131_in","Lrad131_in","T129_K","tau129","M_peak","u_peak_kms"):
            yield dict(step=row["step"],elapsed_s=row["elapsed_s"],field=key,
                       reference=row[key],left_step=a["step"],right_step=b["step"],
                       left_s=a["elapsed_s"],right_s=b["elapsed_s"],left=a[key],right=b[key])


def write(path,records):
    with path.open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(records[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def cost(root,label,last,first=FIRST):
    steps=window(root/"solver.csv",first+1,last).values()
    energy=window(root/"conservation.csv",first+1,last).values()
    dt=math.fsum(float(r["dt_s"]) for r in steps)
    wall=math.fsum(float(r["wall_s"]) for r in steps)
    return dict(run=label,last=last,count=len(steps),elapsed_s=dt,raw_wall_s=wall,
                sim_per_wall=dt/wall,dt_min=min(float(r["dt_s"]) for r in steps),
                rejected_newton=sum(int(r["rejected_newton"]) for r in steps),
                rejected_error=sum(int(r["rejected_error"]) for r in steps),
                peak_abs_rel_imbalance=max(abs(float(r["rel_imbalance"])) for r in energy))


if __name__=="__main__":
    ref,trial,out=map(Path,sys.argv[1:4])
    validate(ref,trial)
    last=int(sys.argv[4])
    ref_curve=history(ref,"thermal",7218)
    trial_curve=history(trial,"split",last)
    samples=list(brackets(ref_curve,trial_curve))
    if remaining(read(ck(trial,last),precise=True)[1],TARGET)!=0:
        raise ValueError("trial did not reach the exact target")
    matched=next(r["right_step"] for r in samples if r["step"]==7214)
    out.mkdir()
    write(out/"cost.csv",[cost(ref,"thermal",7214),cost(trial,"split",matched),
                          cost(trial,"split",last)])
    write(out/"profiles.csv",ref_curve+trial_curve)
    if samples:
        write(out/"brackets.csv",samples)
    print(trial_curve[-1])
    print("remaining seconds",remaining(read(ck(trial,last),precise=True)[1],TARGET))
