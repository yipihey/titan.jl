"""Summarize the interior of the 100-shell mixing replay. Read CSV on stdin."""
import csv
from itertools import groupby
from math import fsum, isfinite
import sys


def summarize(step, rows):
    if [r["zone"] for r in rows] != list(range(1, 100)):
        raise ValueError(f"Expected all 99 interior rows at step {step}")
    if not all(all(map(isfinite, r.values())) and r["dm_g"] > 0 for r in rows):
        raise ValueError(f"Invalid measurement at step {step}")

    ratios = [r["D_cm2_s"] / r["linear_D_cm2_s"] for r in rows if r["linear_D_cm2_s"] > 0]

    def norm(key):
        return fsum(r["dm_g"] * abs(r[key]) for r in rows)

    chem = norm("chemical_dxH2_s")
    shift = fsum(r["dm_g"] * abs(r["mix_dxH2_s"] - r["linear_mix_dxH2_s"]) for r in rows)
    centre = rows[0]
    return dict(
        step=step, positive=len(ratios), less_than_half=sum(d < 0.5 for d in ratios),
        min_ratio=min(ratios, default=None), max_ratio=max(ratios, default=None),
        mix_g_s=norm("mix_dxH2_s"), linear_g_s=norm("linear_mix_dxH2_s"),
        chem_g_s=chem, shift_g_s=shift, shift_over_chem=shift / chem if chem else None,
        centre_D=centre["D_cm2_s"], centre_linear_D=centre["linear_D_cm2_s"],
        centre_mix_s=centre["mix_dxH2_s"], centre_linear_mix_s=centre["linear_mix_dxH2_s"],
        centre_chem_s=centre["chemical_dxH2_s"],
    )


def main():
    steps = [int(s) for s in sys.argv[1:]]
    if not steps or len(set(steps)) != len(steps):
        raise ValueError("Supply the distinct replay steps in order")
    results = []
    for step, group in groupby(csv.DictReader(sys.stdin), lambda r: int(r["step"])):
        results.append(summarize(step, [{k: float(v) for k, v in row.items()} for row in group]))
    if [r["step"] for r in results] != steps:
        raise ValueError("Replay steps differ from requested steps")
    out = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator="\n")
    out.writeheader()
    out.writerows(results)


if __name__ == "__main__":
    main()
