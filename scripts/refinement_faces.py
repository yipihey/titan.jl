"""Compare convective energy crossing fixed shell faces as a step is subdivided.

python3 -B scripts/refinement_faces.py RUN REFINEMENT_DIR [OTHER_DIR ...] --shells 3 4 5

Use independent --shells replays of the same step. The second half is
reported only when the subdivisions include a common midpoint. The script
does not split any accepted step or interpolate any luminosities.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from cloud_prefix import file_digest, pinned_provenance
from refinement_heat import audit


def transport(rows, record):
    """Reduce one shell, including all accepted steps within each bin."""
    n = record["bins"]
    if not rows or int(rows[0]["bin"]) != 1 or int(rows[-1]["bin"]) != n:
        raise ValueError("Incomplete bin range")
    previous = 1
    incoming, outgoing, late = [], [], []
    # TR stage evaluation at (1 - 1/sqrt(2))*dt and endpoint at dt.
    weight = 1/math.sqrt(2)
    for row in rows:
        index = int(row["bin"])
        if not previous <= index <= previous+1:
            raise ValueError("Missing or unordered bins")
        previous = index
        dt = float(row["dt_used"])
        if not 0 < dt < math.inf:
            raise ValueError("Invalid accepted duration")
        for stage,coef in (("tr",weight),("end",1-weight)):
            inner = dt*coef*float(row[stage+"_inner_erg_s"])
            outer = dt*coef*float(row[stage+"_outer_erg_s"])
            if not math.isfinite(inner) or not math.isfinite(outer):
                raise ValueError("Nonfinite integrated luminosity")
            incoming.append(inner)
            outgoing.append(outer)
            if 2*index > n:
                late.append(outer)
    left, right = math.fsum(incoming), math.fsum(outgoing)
    gross = math.fsum(map(abs,outgoing))
    total = gross+math.fsum(map(abs,incoming))
    # Compare integrating fluxes first with differencing powers first.
    # Include both faces in the rounding scale even for nearly zero net
    # heating. Allow eight roundings per evaluation (weight construction,
    # differences, products and final sums) as in refinement_heat. fsum
    # rounds only the final reduction so this does not grow with bin count.
    if (not math.isfinite(total) or not math.isfinite(record["heat_erg"]) or
            abs((left-right)-record["heat_erg"]) > 16*math.ulp(total)):
        raise ValueError("Face balance differs from independently checked heat")
    return dict(**record,accepted=len(rows),inner_erg=left,outer_erg=right,
                gross_outer_erg=gross,second_half_outer_erg=math.fsum(late) if n%2==0 else None)


def combine(levels):
    """Require the same step and exactly reproducible common resolutions."""
    by_level = {}
    step = None
    for records in levels:
        if not records or min(records)!=1:
            raise ValueError("Expected the original step in every replay")
        for n,profile in records.items():
            if not profile:
                raise ValueError("Empty shell profile")
            if step is None:
                step = profile[0]["step"]
            if any(r["step"]!=step or r["bins"]!=n for r in profile):
                raise ValueError("Different steps or bin counts")
            if n in by_level and profile != by_level[n]:
                raise ValueError(f"Different results for {n} bins")
            by_level[n] = profile
    return [r for n in sorted(by_level) for r in by_level[n]]


def read_levels(root,out):
    checked = list(audit(root,out))
    samples = {}
    with (out/"shells.csv").open() as stream:
        for row in csv.DictReader(stream):
            key = int(row["bins"]),int(row["shell"])
            samples.setdefault(key,[]).append(row)
    levels = {}
    for record in checked:
        n,k = record["bins"],record["shell"]
        levels.setdefault(n,[]).append(transport(samples.pop((n,k)),record))
    if samples:
        raise ValueError("Unexpected shell data")
    return levels


def input_hashes(paths):
    """Detect rewrites between the independent reads of the same replay."""
    result = {}
    for path in paths:
        for file in (path/"resolution.csv",path/"substeps.csv",path/"shells.csv",*path.glob("bins-*.h5")):
            result[file] = file_digest(file)
    return result


def replay(root,manifest,paths):
    """Freeze a single verified interval for the explorer, omitting local paths."""
    # Each directory must reproduce the same original interval independently.
    hashes = input_hashes(paths)
    original = None
    levels = []
    for path in paths:
        levels.append(read_levels(root,path))
        with (path/"substeps.csv").open() as stream:
            first = next(csv.DictReader(stream))
        key = dict(step=int(first["step"]),time_s=float(first["time_s"]),
                   dt_s=float(first["dt_used"]),err_est=float(first["err_est"]))
        if original is not None and key != original:
            raise ValueError("Replayed solver clocks or errors differ")
        original = key
    rows = combine(levels)
    if not rows or rows[0]["step"] != original["step"]:
        raise ValueError("Expected one original interval")
    k = original["step"]
    provenance = pinned_provenance(root,manifest,(k-1,k))
    # Default to the shell with the largest absolute density change in the
    # original solve. Break ties in radial order, as in cloud_acoustics.py.
    with (paths[0]/"shells.csv").open() as stream:
        start = [r for r in csv.DictReader(stream) if int(r["bins"])==1]
    if hashes != input_hashes(paths):
        raise ValueError("Heat replay changed during read")
    peak = max(start,key=lambda r:abs(math.log(float(r["final_rho"])/float(r["initial_rho"]))))
    payload = dict(provenance=provenance,interval=original,rows=rows,zone=int(peak["shell"]))
    encoded = json.dumps(payload,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    return dict(payload,sha256=hashlib.sha256(encoded).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("replays",type=Path,nargs="+")
    parser.add_argument("--shells",type=int,nargs="+")
    args = parser.parse_args()
    records = combine(read_levels(args.root,d) for d in args.replays)
    if args.shells:
        if not set(args.shells).issubset(r["shell"] for r in records):
            parser.error("Unknown shell")
        records = [r for r in records if r["shell"] in args.shells]
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
