"""Compare common uncapped initial clocks of runs 89 and 93."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

from check_native_cloud_lw import read as records, require
from compare_cloud_states import check_enabled, checkpoint_config, differences, read


def compare_start(control, trial):
    require((control/"boundary.toml").read_bytes()==(trial/"boundary.toml").read_bytes(),
            "Boundary changed")
    original, new = (records(root/"solver.csv") for root in (control,trial))
    require(len(original)==34 and len(new)>=33,"Expected 33 common steps before the first time cap")
    require(float(original[33]["time_s"])==3.15576e12,"Expected Run 89's 0.1 Myr stop")
    if len(new)>33:
        require(float(new[33]["time_s"])>3.15576e12,"Expected Run 93 to advance beyond the cap")
    fields = ("newton","gmres","h2_transfers","rejected_newton","rejected_error")
    initial = dict.fromkeys(fields,0)
    for step,(a,b) in enumerate(zip([initial,*original[:33]],[initial,*new[:33]],strict=True)):
        if step:
            require(int(a["step"])==int(b["step"])==step,"Step sequence mismatch")
            for key in ("time_s","time_lo_s","dt_s","mode","next_limiter"):
                require(a[key]==b[key],f"Step {step} differs in {key}")
        files = [p/"ck"/f"ck_{step:09d}.h5" for p in (control,trial)]
        if step==0:
            for group in ("/state","/controller","/meta"):
                subprocess.run(["h5diff","-q",*files,group,group],check=True)
        (cfg,clock,x),(other,stop,y) = (read(p,precise=True) for p in files)
        check_enabled(checkpoint_config(cfg),checkpoint_config(other),"solver","correct_thermal_groups")
        require(clock==stop and x.keys()==y.keys() and x["r"]==y["r"],"Clock or grid changed")
        row = dict(step=step,time_s=clock[0],time_lo_s=clock[1])
        for k in fields:
            row[k+"_control"] = int(a[k])
            row[k+"_trial"] = int(b[k])
        for name in ("rho","T","u","w","x_chem_2","E_1","E_3","F_3"):
            low = (x["ir_lo"],y["ir_lo"]) if name=="E_1" else None
            d = differences(clock[0],name,x[name],y[name],low)
            row[name+"_abs"] = d["max_abs"]
            row[name+"_over_peak"] = d["relative_sup"]
        yield row


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control",type=Path)
    parser.add_argument("trial",type=Path)
    for row in compare_start(**vars(parser.parse_args())):
        if row["step"]==0:
            output = csv.DictWriter(sys.stdout,row.keys(),lineterminator="\n")
            output.writeheader()
        output.writerow(row)
