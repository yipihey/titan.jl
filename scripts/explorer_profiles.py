"""Lossless byte-plane transport and frozen explorer copies. No checkpoint writes."""
import gzip
import hashlib
import json
from pathlib import Path

LAYOUT = "byteplanes-v1"
TEXT_LAYOUT = "text-v1"
BINARY = "frames.b4.gz"
INDEX = "snapshot.json"


def planes(raw):
    """Group corresponding bytes of each four-byte sample. Preserve NaN payloads."""
    if len(raw) % 4:
        raise ValueError("Incomplete Float32 sample")
    return b"".join(raw[i::4] for i in range(4))


def interleave(data):
    n, remainder = divmod(len(data), 4)
    if remainder:
        raise ValueError("Incomplete byte planes")
    raw = bytearray(len(data))
    for i in range(4):
        raw[i::4] = data[i*n:(i+1)*n]
    return bytes(raw)


def gzip_ok(header):
    # An explicit gzip preference takes precedence over a wildcard.
    wildcard = False
    for item in header.lower().split(","):
        coding, _, params = item.strip().partition(";")
        if coding.strip() not in ("gzip", "*"):
            continue
        try:
            quality = float(params.strip().removeprefix("q=")) if params else 1.
        except ValueError:
            quality = 0.
        enabled = 0 < quality <= 1
        if coding.strip() == "gzip":
            return enabled
        wildcard = enabled
    return wildcard


def matched_prefix(raw, offered, *, alignment=4):
    """A restart can replace an arbitrary prefix, even at the same length."""
    size, _, digest = offered.partition(":")
    if not size.isdecimal() or len(size) > 20 or len(digest) != 64:
        return 0
    n = int(size)
    if not 0 < n <= len(raw) or n % alignment:
        return 0
    return n if hashlib.sha256(memoryview(raw)[:n]).hexdigest() == digest else 0


def frame_size(meta):
    offset = 0
    width = 4 * len(meta["fields"])
    if not width or not meta["frames"]:
        raise ValueError("Missing profile data")
    for f in meta["frames"]:
        if f["off"] != offset or type(f["n"]) is not int or f["n"] <= 0:
            raise ValueError("Invalid frame layout")
        offset += f["n"] * width
    return offset


# Only the public provenance and physical interpretation of a run travel
# with the snapshot. Never reuse a worker status, filesystem path or version.
PUBLIC = ("label","commit","source_id","provenance_id","gas_epoch","red_density",
          "transient_ir","h2_cia","regular_sphere","julia_output","review","clock_stop","retry_stop",
          "radiation_replay_id","heat_replay_id","tracer_replay_id","ir_replay_id")


def pack(run, dest):
    """Freeze the joined view at a single published version. Originals stay intact."""
    dest = Path(dest)
    if run.snapshot is not None:
        raise ValueError("Source is already a packed snapshot")
    if dest.resolve().is_relative_to(run.root):
        raise ValueError("Choose a new directory outside the run")
    entry = run.describe()
    v = entry["version"]
    meta = run.read("frames.json",v)
    length = frame_size(json.loads(meta))
    raw = run.read("frames.f32",v)
    if len(raw) < length:
        raise ValueError("Truncated profile data")
    # A writer may already have appended the next unpublished frame.
    output = {"frames.json":meta, BINARY:gzip.compress(planes(raw[:length]),compresslevel=6,mtime=0)}
    if entry["perf"]:
        output["perf.csv"] = run.read("perf.csv",v)
    if run.version() != v:
        raise ValueError("Run changed while packing")
    snapshot = dict(layout=LAYOUT, source={k:entry[k] for k in PUBLIC if k in entry},
                    raw_sha256=hashlib.sha256(raw[:length]).hexdigest(),
                    files={k:hashlib.sha256(data).hexdigest() for k,data in output.items()})
    dest.mkdir()
    for name,data in output.items():
        (dest/name).write_bytes(data)
    (dest/INDEX).write_text(json.dumps(snapshot,indent=2,allow_nan=False)+"\n")
    print(f"Saved {entry['frames']} frames in {dest} ({length:,} → {len(output[BINARY]):,} profile bytes)")


def inspect_snapshot(root):
    path = root / INDEX
    if path.is_symlink():
        raise ValueError("Unexpected snapshot link")
    doc = json.loads(path.read_bytes())
    required = {"frames.json",BINARY}
    if (doc["layout"] != LAYOUT or set(doc["files"]) not in (required,required|{"perf.csv"})
            or (root/"perf.csv").exists() != ("perf.csv" in doc["files"])
            or (root/"frames.f32").exists()):
        raise ValueError("Invalid packed explorer layout")
    for name, digest in doc["files"].items():
        file = root / name
        if file.is_symlink() or hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError("Changed packed explorer file")
    raw = interleave(gzip.decompress((root/BINARY).read_bytes()))
    meta = json.loads((root/"frames.json").read_bytes())
    if hashlib.sha256(raw).hexdigest() != doc["raw_sha256"] or len(raw) != frame_size(meta):
        raise ValueError("Invalid profile digest or shape")
    for kind in ("radiation","heat","ir","tracer"):
        key = kind+"_replay_id"
        recorded = meta.get(key) if kind in ("ir","tracer") else meta.get(kind+"_replay",{}).get("sha256")
        if key in doc["source"] and doc["source"][key] != recorded:
            raise ValueError("Snapshot replay identity differs from frame index")
    return {k:doc["source"][k] for k in PUBLIC if k in doc["source"]}
