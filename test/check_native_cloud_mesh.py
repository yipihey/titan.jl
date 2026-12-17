"""Compare central cloud states at matched clocks after refining the first sphere."""
import csv
import math
from pathlib import Path
import sys

from compare_cloud_states import read


def comparison(coarse, fine, histories):
    states = []
    for directory in (coarse, fine):
        _, clock, state = read(directory / "ck/ck_000000000.h5", precise=True)
        if clock != (0., 0.) or state["r"][0] != 0 or state["m"][0] != 0:
            raise ValueError("Expected an initial cloud with regular origin")
        states.append(state)
    a, b = states
    sizes = (len(a["r"])-1,len(b["r"])-1)
    if sizes not in ((71,86),(86,101)) or a["r"][1] != b["r"][16]:
        raise ValueError("Unexpected first sphere")
    # The two log meshes are constructed separately. Report their actual offsets.
    offsets = {}
    for key in ("r", "m", "u", "rho", "T", "x_chem_2", "E_3"):
        pairs = zip(a[key][1:], b[key][16:], strict=True)
        offsets["initial_rel_"+key] = max(abs(x-y)/max(abs(x),abs(y)) if x != y else 0.
                                          for x, y in pairs)
    for nz, table in zip(sizes, histories, strict=True):
        with table.open() as stream:
            records = list(csv.DictReader(stream))
        for target in (100000, 1000000, 3000000):
            end, = [i for i, row in enumerate(records)
                    if (float(row["time_s"]), float(row["time_lo_s"])) == (target*31557600, 0.)]
            prefix = records[:end+1]
            if [int(row["step"]) for row in prefix] != list(range(1, end+2)):
                raise ValueError("Missing accepted steps")
            last = prefix[-1]
            yield dict(nz=nz, years=target, step=end+1, T_K=last["T_c"], rho=last["rho_c"],
                       xH2=last["xH2_c"], gas_msun=last["gas_msun"],
                       lw_exposure=math.fsum(float(r["lw_dt_forward_bound"]) for r in prefix),
                       gmres=sum(int(r["gmres"]) for r in prefix),
                       h2_transfers=sum(int(r["h2_transfers"]) for r in prefix), **offsets)


if __name__ == "__main__":
    coarse, fine, *histories = map(Path, sys.argv[1:])
    rows = list(comparison(coarse, fine, histories))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
