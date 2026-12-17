"""Compare instrumented immediate and deferred LW setup at fixed physical time."""
import csv
from pathlib import Path
import subprocess
import sys
import tomllib

from check_later_cloud_steps import measure, read, require
from compare_cloud_states import compare


def report(root):
    for i,label in enumerate(("3","14","27","77","109","151","free-151"),1):
        n = int(label.split("-")[-1])
        sample = root/f"{i}-{label}"
        folder = f"1-{label}"
        ref = sample/"control"/folder
        start,end = (f"ck/ck_{k:09d}.h5" for k in (n-1,n))
        cfg = tomllib.loads((ref/"config.toml").read_text())
        require(cfg["solver"]["precond_lw"],"Expected LW preconditioning")
        for mode in ("control","delay"):
            parent = sample/mode
            run = parent/folder
            cost, = read(parent/"setup.csv")
            require(cost["label"]==label and cost["delayed"]==str(mode=="delay").lower(),
                    "Wrong case")
            for key in ("config.toml","boundary.toml"):
                require((ref/key).read_bytes()==(run/key).read_bytes(),"Changed "+key)
            subprocess.run(["h5diff","-q",ref/start,run/start],check=True)
            clock,_,work = measure(run,n,cfg)
            if mode=="control":
                reference = clock
            require(reference==clock,"Different endpoint")
            if i==1:
                warm = sample/("warm" if mode=="control" else "warm-delay")
                subprocess.run(["h5diff","-q",warm/folder/end,run/end],check=True)
                require(read(warm/"setup.csv")==[cost],"Changed work after compilation")
            gaps = {row["field"]:row for row in compare(ref/end,run/end)}
            yield dict(**cost,**work,T_K=gaps["T"]["max_abs"],rho_rel=gaps["rho"]["max_fractional"],
                       x_H2=gaps["x_chem_2"]["max_abs"],LW_rel=gaps["E_3"]["relative_sup"],
                       IR_rel=gaps["E_1"]["relative_sup"])


if __name__=="__main__":
    result = list(report(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
