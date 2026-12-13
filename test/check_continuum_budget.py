"""Compare the accepted-step diagnostic with an independent central replay.

python3 -B test/check_continuum_budget.py ORIGINAL radiation.csv radiation_budget.csv
"""
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_radiation import check
from compare_cloud_states import read, shell_volume


def verify(root, stages, budgets):
    # The stage reader checks group, clock, history and both endpoint states.
    groups = {}
    for row in check(root,stages,details=True):
        groups.setdefault(row["step"],[]).append(row)
    with budgets.open() as stream:
        previous = None
        for record in csv.DictReader(stream):
            k = int(record["step"])
            if previous is not None and k != previous+1:
                raise ValueError("Incomplete radiation budget")
            previous = k
            rows = groups[k]
            dt = float(record["dt_s"])
            _,time,state = read(root/"ck"/f"ck_{k:09d}.h5")
            if time!=rows[0]["time_s"] or dt!=rows[0]["dt_s"]:
                raise ValueError("Different step clocks")
            shell = int(record["shell"])
            r = state["r"]
            if not 1 <= shell < len(r):
                raise ValueError("Invalid peak shell")
            E = math.fsum(state[f"E_{g}"][shell-1] for g in range(1,len(rows)+1))
            energy = E*shell_volume(r[shell-1],r[shell])
            area = 4*math.pi*r[1]**2
            w = 1/math.sqrt(2)
            terms = [(w*dt*area*g["mid_residual"],(1-w)*dt*area*g["end_residual"]) for g in rows]
            signed = math.fsum(terms[0])
            gross = math.fsum(abs(v) for pair in terms for v in pair)
            def compare(field,value,scale):
                actual = float(record[field])
                # Cover the two quadrature representations, flux/area
                # conversion and the direct sum over two terms per group.
                if not math.isfinite(actual) or abs(actual-value) > (12+2*len(rows))*math.ulp(scale):
                    raise ValueError(f"Inconsistent {field} at {k}")
            compare("energy_erg",energy,energy)
            compare("centre_group1_erg",signed,math.fsum(map(abs,terms[0])))
            centre_ratio = gross/rows[0]["final_total_erg"]
            if shell == 1:
                compare("gross_erg",gross,gross)
                compare("relative",centre_ratio,centre_ratio)
                index = max(range(len(terms)),key=lambda i:sum(map(abs,terms[i])))
                if index+1 != int(record["group"]):
                    raise ValueError("Different dominant central group")
            elif not 0 <= centre_ratio <= float(record["relative"]):
                raise ValueError("Reported maximum below central error")
            yield dict(step=k,centre_group1_erg=signed,centre_gross_erg=gross,
                       centre_relative=centre_ratio,peak_shell=shell,peak_energy_erg=energy)
        if previous is None:
            raise ValueError("Missing accepted steps")


if __name__ == "__main__":
    rows = list(verify(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
