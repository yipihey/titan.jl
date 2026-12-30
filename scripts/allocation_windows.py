"""Summarize complete, inclusive step windows in an allocation observer log."""
import csv
import hashlib
import io
import math
from pathlib import Path
import sys
from watch_allocations import validate_history


def summarize(rows, first, last):
    data = [r for r in rows if first <= int(r["step"]) <= last]
    if first > last or len(data)!=last-first+1 or any(
            int(r["step"])!=k for k,r in enumerate(data,first)):
        raise ValueError("A complete ordered window is required")
    if any(not (0<float(r["dt_s"])<math.inf and
                0<=float(r["step_gc_s"])<=float(r["wall_s"])<math.inf and
                float(r["wall_s"])>0) for r in data):
        raise ValueError("Invalid worker timing")
    count = len(data)
    wall = math.fsum(float(r["wall_s"]) for r in data)
    dt = math.fsum(float(r["dt_s"]) for r in data)
    gc = math.fsum(float(r["step_gc_s"]) for r in data)
    allocated = sum(int(r["step_allocated_bytes"]) for r in data)
    return dict(first=first,last=last,steps=count,physical_s=dt,wall_s=wall,
                physical_per_wall=dt/wall,wall_per_step=wall/count,
                bytes_per_step=allocated/count,gc_fraction=gc/wall,
                peak_rss_bytes=max(int(r["process_peak_rss_bytes"]) for r in data),
                **{k:sum(int(r[k]) for r in data) for k in
                   ("newton","gmres","h2_transfers","rejected_error","rejected_newton")})


def validated_samples(root, log):
    # Use one immutable snapshot while the observer continues to append.
    stream = io.StringIO(log.read_text())
    source = hashlib.sha256((root/"provenance.json").read_bytes()).hexdigest()
    validate_history(root,stream,source)
    stream.seek(0)
    return list(csv.DictReader(stream))


def main(root, log, windows):
    rows = validated_samples(root, log)
    output = [summarize(rows,*map(int,w.split("-"))) for w in windows]
    writer = csv.DictWriter(sys.stdout,fieldnames=list(output[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(output)


if __name__=="__main__":
    if len(sys.argv)<4:
        sys.exit("Expected RUN OBSERVER.csv FIRST-LAST [FIRST-LAST ...]")
    main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
