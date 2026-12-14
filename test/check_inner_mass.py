"""Compare --trial replays differing only in an already prescribed inner mass.

Check all datasets outside the mass vector with h5diff, then compare the
entire mass vector except for the constrained entry. Report zero drift as
well as nonzero drift. Use the fixed spherical origin only.
"""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from compare_cloud_cost import trial
from compare_cloud_states import checkpoint_config, read, shell_volume


def check(control, candidate):
    for a,b in zip(trial(control),trial(candidate),strict=True):
        for key in ("step","dt_s","newton","gmres","transfers","reuses",
                    "rejected_newton","rejected_error","dual_calls"):
            if a[key] != b[key]:
                raise ValueError(f"Changed {key} at step {a['step']}")
        name = f"trial-{a['step']}.h5"
        left,right = control/name,candidate/name
        subprocess.run(["h5diff","-q","--exclude-path","/state/m",left,right],check=True)
        cfg,clock,x = read(left,precise=True)
        spec,when,y = read(right,precise=True)
        mesh = checkpoint_config(cfg)["mesh"]
        if (cfg != spec or clock != when or mesh["geometry"] != "spherical" or
                not mesh["regular_centre"] or mesh["inner_mass"] != 0.0):
            raise ValueError("Expected identical regular-centre inputs and clocks")
        if y["m"][0] != 0 or y["r"][0] != 0 or y["u"][0] != 0:
            raise ValueError(f"Nonzero origin at step {a['step']}")
        if len(y["m"]) != len(y["rho"])+1 or x["m"][1:] != y["m"][1:]:
            raise ValueError(f"Changed interior mass at step {a['step']}")
        gas = shell_volume(0.,y["r"][1])*y["rho"][0]
        yield dict(step=a["step"],time_s=when[0],time_lo_s=when[1],
                   control_origin_g=x["m"][0],trial_origin_g=y["m"][0],
                   first_face_g=y["m"][1],density_volume_g=gas,
                   mass_gap_g=y["m"][1]-gas,gmres=a["gmres"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control",type=Path)
    parser.add_argument("candidate",type=Path)
    args = parser.parse_args()
    rows = list(check(args.control,args.candidate))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
