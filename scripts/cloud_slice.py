"""Copy a verified interval of a managed cloud into an independent analysis directory.

FIRST is the handoff profile. Step integrals begin at FIRST+1.
On a single APFS volume, checkpoint copies can share unchanged blocks.
The logical sizes and SHA-256 digests remain the same. Budget for full
copies when exporting elsewhere. No writer state is copied. Use the
original managed run for continuation.
"""
import argparse
import csv
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory

from cloud_prefix import INPUTS, collect, continuation_step, history, performance_clock, pinned_provenance


def copy_checkpoints(run, out, steps):
    """Create a private checkpoint directory with independently writable files."""
    source, dest = run/"ck", out/"ck"
    dest.mkdir(mode=0o700)
    names = [f"ck_{step:09d}.h5" for step in steps]
    if sys.platform=="darwin" and source.stat().st_dev==dest.stat().st_dev:
        # Request copy-on-write on APFS. cp falls back to copying on volumes
        # without cloning. Batch short relative names to bound argument bytes.
        dest = dest.resolve()
        for start in range(0, len(names), 512):
            subprocess.run(["/bin/cp", "-c", *names[start:start+512], dest],
                           cwd=source, check=True)
        # A clone inherits the original mode, including read-only checkpoints.
        for name in names:
            (dest/name).chmod(0o600, follow_symlinks=False)
    else:
        for name in names:
            copyfile(source/name,dest/name)


def slice_frames(source, dest, first, last, clocks):
    """Rebase binary offsets without unpacking or rounding any profile values."""
    select_frames(source,dest,range(first,last+1),clocks)


def select_frames(source,dest,steps,clocks):
    """Copy an ordered subset, checking contiguity within every consecutive pair."""
    steps=list(steps)
    wanted=set(steps)
    if not steps or steps!=sorted(wanted) or steps[0]<0:
        raise ValueError("Expected increasing nonnegative steps")
    dest.mkdir()
    index = json.loads((source/"frames.json").read_bytes())
    col = index["scalars"].index("step")
    frames = [f for f in index["frames"] if f["s"][col] in wanted]
    if [f["s"][col] for f in frames]!=steps:
        raise ValueError("Need one ordered profile for every checkpoint")
    index["frames"] = frames
    keys = index["scalars"]
    for f in frames:
        s = dict(zip(keys,f["s"],strict=True))
        if (s["time_s"],s.get("time_lo_s",0))!=clocks[s["step"]]:
            raise ValueError("Checkpoint and profile clocks differ")
    with (source/"frames.f32").open("rb") as src, (dest/"frames.f32").open("xb") as out:
        for i,f in enumerate(frames):
            if i==0 or steps[i]!=steps[i-1]+1:
                if f["off"]<src.tell():
                    raise ValueError("Overlapping binary profiles")
                src.seek(f["off"])
            if src.tell()!=f["off"] or f["n"]<=0:
                raise ValueError("Noncontiguous binary profiles")
            f["off"] = out.tell()
            size = 4*f["n"]*len(index["fields"])
            buf = src.read(size)
            if len(buf)!=size:
                raise ValueError("Truncated binary profile")
            out.write(buf)
    (dest/"frames.json").write_text(json.dumps(index,separators=(",",":"),allow_nan=False))


def archive(run,first,last,dest,parent=None):
    origin = continuation_step(parent,run) if parent else 0
    _copy_interval(run,first,last,dest,origin,parent)


def _copy_interval(run,first,last,dest,origin,parent):
    """Copy only after the caller has verified this segment's join policy."""
    if dest.exists() or any(root.resolve() in (dest.resolve(),*dest.resolve().parents)
                            for root in (run,parent) if root):
        raise ValueError("Choose a new directory outside all managed runs")
    if not origin<=first<last:
        raise ValueError("Expected an increasing interval within the segment")
    files = collect(run,last,start=origin)
    hashes = files.pop("prefix.sha256").splitlines(keepends=True)
    with TemporaryDirectory(dir=dest.parent) as temp:
        out = Path(temp)/"slice"
        pin = out/"pin"
        pin.mkdir(parents=True)
        # The manifest contains the ordered shared inputs followed by one digest per state.
        (pin/"prefix.sha256").write_bytes(b"".join(hashes[:len(INPUTS)]+hashes[len(INPUTS)+first-origin:]))
        for name in INPUTS:
            copyfile(run/name,out/name)
        copy_checkpoints(run,out,range(first,last+1))
        pinned_provenance(out,pin/"prefix.sha256",range(first,last+1))
        perf,rows = history(run/"export/perf.csv",((k,None) for k in range(origin+1,last+1)))
        # collect already compared the diagnostic clocks against each HDF5 file.
        clocks = {float(r["step"]):(float(r["time_s"]),float(r.get("time_lo_s",0)))
                  for r in csv.DictReader(files["diagnostics.csv"].decode().splitlines())}
        if any(performance_clock(r)!=clocks[int(r["step"])] for r in rows):
            raise ValueError("Step and checkpoint clocks differ")
        slice_frames(run/"export",out/"export",first,last,clocks)
        files["perf.csv"] = perf
        for name,data in files.items():
            header,*rows = data.splitlines(keepends=True)
            start = first if name=="diagnostics.csv" else first+1
            directory = out/"export" if name=="perf.csv" else pin
            (directory/name).write_bytes(header+b"".join(row for row in rows if float(row.split(b",",1)[0])>=start))
        out.rename(dest)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("first",type=int)
    parser.add_argument("last",type=int)
    parser.add_argument("dest",type=Path)
    parser.add_argument("--parent",type=Path)
    args = parser.parse_args()
    archive(args.run,args.first,args.last,args.dest,args.parent)
