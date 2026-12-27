"""Compare first central density crossings using the common initial free-fall clock."""
from math import log10, pi, sqrt
from pathlib import Path
import sys

from cloud_prefix import file_digest
from compare_cloud_states import read, checkpoint_config
from graded_crossing import write
from graded_timestep import read as ledger
from refinement_cost import remaining


def history(paths,cfg):
    samples = []
    for step,path in paths:
        raw,clock,state = read(path,precise=True)
        if checkpoint_config(raw)!=cfg:
            raise ValueError("Configuration change")
        if samples and (clock<=samples[-1][1] or step!=samples[-1][0]+1):
            raise ValueError("Missing step or misordered clock")
        samples.append((step,clock,log10(state["rho"][0]/1.6735575e-24),
                        state["T"][0],state["x_chem_2"][0],file_digest(path)))
    return samples


def trial_paths(split,folders):
    yield 351,split/"next-350.h5"
    for folder in folders:
        for row in ledger(folder/"steps.csv"):
            if row["label"]=="both":
                step = int(row["step"])
                yield step,folder/f"step-{step}.h5"


def crossing(rows,level):
    for a,b in zip(rows,rows[1:]):
        if a[2]<level<=b[2]:
            f = (level-a[2])/(b[2]-a[2])
            offset = f*remaining(a[1],b[1])
            return a,b,offset,a[3]+f*(b[3]-a[3]),a[4]+f*(b[4]-a[4])
    raise ValueError("Unbracketed level")


def report(fine,split,folders):
    def ck(step):
        return fine/"ck"/f"ck_{step:09d}.h5"
    raw,clock,s = read(ck(0),precise=True)
    cfg = checkpoint_config(raw)
    if clock!=(0.,0.):
        raise ValueError("Expected the initial cloud")
    unit = sqrt(3*pi/(32*6.67430e-8*s["rho"][0]))
    trial = history(trial_paths(split,folders),cfg)
    # Use archived fine steps through the last one before the output cap.
    if len(folders)==4:
        stop = 630
        levels = [i/4 for i in range(81,88)] + [log10(1e-2/1.6735575e-24)]
    elif len(folders)==3:
        stop = 571
        levels = [i/4 for i in range(50,81)]
    else:
        raise ValueError("Expected first, core, molecular and optionally formation")
    ref = history(((i,ck(i)) for i in range(350,stop+1)),cfg)
    for level in levels:
        if level>min(trial[-1][2],ref[-1][2]):
            raise ValueError("Requested phase not reached")
        a,b,f,T,x = crossing(ref,level)
        c,d,g,U,y = crossing(trial,level)
        delta = remaining(a[1],c[1])+g-f
        low,high = remaining(b[1],c[1]),remaining(a[1],d[1])
        if not low<=delta<=high:
            raise ValueError("Timing outside accepted brackets")
        yield dict(logn=level,ref_step=b[0],trial_step=d[0],shift_tff=delta/unit,
                   lower_tff=low/unit,upper_tff=high/unit,T_ref=T,T_trial=U,T_fraction=U/T-1,
                   xH2_ref=x,xH2_trial=y,delta_xH2=y-x,ref_before=a[5],ref_after=b[5],
                   trial_before=c[5],trial_after=d[5])


if __name__=="__main__":
    out,fine,split,*folders = map(Path,sys.argv[1:])
    write(out,list(report(fine,split,folders)))
