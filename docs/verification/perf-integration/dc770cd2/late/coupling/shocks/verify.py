"""Check the paired velocity experiments and extract the signed power budget."""
import csv
import math
import sys
from pathlib import Path


def read(file):
    with file.open() as stream:
        return list(csv.DictReader(stream))


def power_budget(path):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "step", "total_erg_s", "negative_erg_s", "flux_sum_erg_s",
                     "cell4_erg_s", "cell117_erg_s", "visc117_erg_s", "compression117_erg_s",
                     "max_balance_mismatch_erg_s", "gross_local_power_erg_s"])
    controls = {}
    for case in ("slab828", "moment829", "bounded833"):
        data = read(path / (case + "-power.csv"))
        for step in (4463, 4464, 4476, 4700):
            rows = [r for r in data if int(r["step"]) == step]
            if [int(r["k"]) for r in rows] != list(range(1,210)):
                raise ValueError("Incomplete or unordered grid")
            def column(key):
                return [float(r[key]) for r in rows]
            kinetic, flux = column("kinetic"), column("flux")
            if not all(math.isfinite(x) for x in kinetic + flux):
                raise ValueError("Nonfinite energy")
            if abs(math.fsum(flux)) > math.ulp(math.fsum(map(abs,flux))):
                raise ValueError("Internal excess flux failed to telescope")
            if case == "slab828":
                controls[step] = rows
            mismatch = []
            for a,b in zip(rows,controls[step]):
                for key in ("flux","compression","viscosity"):
                    if a[key] != b[key]:
                        raise ValueError(f"{key} changed at {step}, shell {a['k']}")
                # Net instantaneous gas power enters the equation with a minus sign.
                terms = [float(r[k]) for r in (a,b) for k in ("gas_row","kinetic")]
                difference = math.fsum(terms[:2]+[-x for x in terms[2:]])
                # The thermal residual sums large opposing terms. Report the
                # mismatch against the actual local power scale below.
                if not math.isfinite(difference):
                    raise ValueError("Nonfinite gas balance")
                scale = math.fsum(abs(float(r[k])) for r in (a,b)
                                  for k in ("gas_row","recon","flux","compression","viscosity"))
                mismatch.append((abs(difference), scale))
            writer.writerow([case,step,math.fsum(kinetic),math.fsum(min(x,0) for x in kinetic),
                             math.fsum(flux),kinetic[3],kinetic[116],
                             column("viscosity")[116],column("compression")[116],*max(mismatch)])


if __name__ == "__main__":
    power_budget(Path(sys.argv[1]))
