"""Compare the published Float32 gravity with an independent spherical integral.

python3 -B test/check_gravity_frames.py RUN STEP [STEP ...]
"""
import argparse
from pathlib import Path
import sys
import tomllib

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_cloud_forces import snapshot, check_gravity


def verify(root, steps):
    halo = tomllib.loads((root/"boundary.toml").read_text()).get("ext_halo")
    for step in steps:
        snap = snapshot(root,step)
        check_gravity(snap,halo)
        print(snap.config["hydro"].get("gravity_weight","node"),step,
              snap.time,len(snap.mass)-1,"h2_pops" in snap.state)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("steps",nargs="+",type=int)
    args = parser.parse_args()
    verify(args.run,args.steps)
