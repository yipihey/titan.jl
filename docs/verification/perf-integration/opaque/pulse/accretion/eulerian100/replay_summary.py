"""Summarize replay energy in ergs and endpoint differences on the fixed grid."""
import csv
import math
import re
import subprocess
import sys
from pathlib import Path

from compare import rows


def fields(path):
    command = ["h5dump", "-y", "-m", "%.17g"]
    for key in ("T", "rho", "u"):
        command.extend(["-d", "/state/" + key])
    raw = subprocess.check_output([*command, path], text=True)
    return [list(map(float, s.replace(",", " ").split()))
            for s in re.findall(r"DATA \{([^}]+)\}", raw)]


def summarize(root):
    data = list(rows(root / "steps.csv"))
    if len(data) != 14:
        raise ValueError("incomplete refinement")
    for n in (1, 2, 4):
        profiles = []
        budgets = []
        for flag in ("false", "true"):
            tag = f"n{n}-{flag}"
            steps = [r for r in data if r["trial"] == tag]
            if (len(steps) != n or any(float(r["dt_s"]) != 16384/n for r in steps)):
                raise ValueError(f"unexpected step sequence in {tag}")
            def total(key):
                return math.fsum(float(s[key]) for s in steps)
            error = total("imbalance")
            if not math.isclose(error, total("dE")+total("flux")-total("src"),
                                abs_tol=1e-14*sum(abs(total(k)) for k in ("dE","flux","src"))):
                raise ValueError("inconsistent energy ledger")
            budgets.append(error)
            profiles.append(fields(root / f"{tag}.h5"))
        diffs = []
        for k, (a,b) in enumerate(zip(*profiles, strict=True)):
            delta = [(y-x)/x if k<2 else (y-x)/1e5 for x,y in zip(a,b,strict=True)]
            j = max(range(len(delta)), key=lambda i: abs(delta[i]))
            diffs.extend([j+1,delta[j]])
        yield [n,*budgets,*diffs]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("n uncorrected_erg corrected_erg T_zone dT_over_T rho_zone drho_over_rho u_face du_kms".split())
    writer.writerows(summarize(Path(sys.argv[1])))
