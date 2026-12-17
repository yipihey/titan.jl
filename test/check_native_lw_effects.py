"""Check the frozen-equation comparison and the independent illumination probe."""
import csv
import math
from pathlib import Path
import subprocess
import sys

from check_native_cloud_lw import read, require


def probe(root):
    rows = read(root/"equations/rows.csv")
    require([int(r["k"]) for r in rows] == list(range(1,101)), "Wrong mesh")
    for r in rows:
        require(int(r["changed"]) == 0 and float(r["gas"]) == 0, "Changed material equation")
        # Normalize by the largest old/new stored energy before cancellation.
        # Allow both evaluations' arithmetic in the storage and BDF products.
        require(max(float(r["err"]), float(r["herr"])) <= 16*math.ulp(1.), "Storage mismatch")
    # Re-evaluating the frozen probes after the solve cannot affect the state.
    for group in ("state","controller","meta"):
        subprocess.run(["h5diff","-q",root/"tr1/ck/ck_000000134.h5",
                        root/"response/ck/ck_000000134.h5","/"+group],check=True)
    for i in (1,2):
        for name in ("block.csv","shells.csv"):
            p = f"end-{i}/"+name
            require((root/"tr1"/p).read_bytes() == (root/"response"/p).read_bytes(), "Different stage")
    raw = read(root/"response/effects.csv")
    require(len(raw) == 400, "Expected two tests at each stage")
    for kind in ("correction","pulse"):
        for i in (1,2):
            stage = [r for r in raw if int(r["stage"]) == i and r["kind"] == kind]
            require([int(r["k"]) for r in stage] == list(range(1,101)), "Missing response")
            if kind == "pulse":
                require(all(abs(float(r["exposure"])-1) <= 8*math.ulp(1.) for r in stage),
                        "Wrong unshielded illumination")
            record = dict(stage=i, kind=kind)
            for key in ("exposure","thermal","momentum","h2","species"):
                values = [(abs(float(r[key])), int(r["k"])) for r in stage
                          if key != "momentum" or r["k"] != "1"]
                require(all(math.isfinite(v) for v,k in values), "Invalid response")
                record[key], record[key+"_index"] = max(values)
                if record[key] == 0:
                    record[key+"_index"] = None
            if kind == "pulse":
                require(record["h2"] > 1.e-6, "Pulse did not affect chemistry at the coupling scale")
            yield record


if __name__ == "__main__":
    rows = list(probe(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
