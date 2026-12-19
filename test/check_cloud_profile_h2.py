"""Compare saved-profile estimates against full-precision endpoint replays.

python3 -B test/check_cloud_profile_h2.py RUN PROFILE_CSV REPLAY_CSV [...]
"""
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_central_h2 import history


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def verify(root, table, replays):
    rows = read(table)
    profiles = {int(row["step"]):row for row in rows}
    if len(profiles) != len(rows):
        raise ValueError("Repeated profile")
    for replay in replays:
        for ref in history(root,sorted(read(replay),key=lambda row:int(row["step"]))):
            step = ref["step"]
            row = profiles[step]
            for field in ("time_s","xH2","face_xH2","outward_g_s","advection_s"):
                if float(row[field]) != ref[field]:
                    raise ValueError(f"Different {field} at {step}")
            mix, chem, total = (abs(float(row[k])-ref[k]) for k in ("mixing_s","chemistry_s","total_s"))
            # Check both rates individually before allowing their errors to cancel.
            bound = float(row["profile_error_s"])
            if not (mix+chem <= bound and total <= bound):
                raise ValueError(f"Profile error exceeds Float32 allowance at {step}")
            yield dict(run=root.name,step=step,mix_error_s=mix,chem_error_s=chem,
                       net_error_s=total,profile_error_s=bound)


if __name__ == "__main__":
    root,table,*replays = map(Path,sys.argv[1:])
    checks = list(verify(root,table,replays))
    if not checks:
        raise ValueError("Expected at least one replay")
    writer = csv.DictWriter(sys.stdout, fieldnames=checks[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(checks)
