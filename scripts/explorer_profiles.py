"""Lossless byte-plane transport and frozen explorer copies. No checkpoint writes."""
import gzip
import hashlib
import json
from pathlib import Path

LAYOUT = "byteplanes-v1"
DELTA = "frame-delta-v1"
SERIES = "delta-series-v1"
ARCHIVE = "frames.series.xz"
TEXT_LAYOUT = "text-v1"
BINARY = "frames.b4.gz"
INDEX = "snapshot.json"


def line_fields(header):
    """Older stage ledgers have closure measurements without solver counts."""
    closure = ("solves","held_erg_s","escaped_erg_s","relative","thermal")
    work = ("newton","gmres","predictions","first_thermal","thermal_zone")
    present = set(header or ()).intersection(work)
    if present and len(present)!=len(work):
        raise ValueError("Incomplete H₂ stage work columns")
    return closure + work if present else closure


def fixed_stride(meta):
    """Only predict across equal-sized frames. Changing grids retain v1."""
    frames = meta["frames"]
    if len(frames) < 2 or any(f["n"] != frames[0]["n"] for f in frames):
        return 0
    return 4 * len(meta["fields"]) * frames[0]["n"]


def frame_delta(raw, stride, *, decode=False):
    """Subtract the preceding frame as one little-endian integer modulo 256**stride.

    Borrow propagates across words within a frame. Reset at every boundary.
    The first frame of each response is literal, including on live appends.
    """
    if not stride or len(raw) <= stride:
        return raw
    if stride < 0 or stride % 4:
        raise ValueError("Invalid frame stride")
    data = memoryview(raw)
    out = bytearray(len(raw))
    previous = 0
    mask = (1 << (8 * stride)) - 1
    for pos in range(0, len(raw), stride):
        block = data[pos:pos+stride]
        current = int.from_bytes(block, "little")
        # A writer can already have started an unpublished frame.
        if len(block) < stride:
            mask = (1 << (8 * len(block))) - 1
        value = (current + previous if decode else current - previous) & mask
        out[pos:pos+stride] = value.to_bytes(len(block), "little")
        previous = value if decode else current
    return out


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
          "radiation_edges_ev","compensated_atomic_lines",
          "transient_ir","matched_ir","h2_cia","regular_sphere","central_work","julia_output","review","clock_stop","retry_stop",
          "radiation_replay_id","heat_replay_id","tracer_replay_id","ir_replay_id","depth_replay_id")


def transpose(data, width):
    """Turn a matrix of byte rows into columns, including negative-zero and NaN bits."""
    if width <= 0 or len(data) % width:
        raise ValueError("Incomplete profile matrix")
    height = len(data) // width
    out = bytearray(len(data))
    for i in range(width):
        out[i*height:(i+1)*height] = data[i::width]
    return out


def unpack(data, stride, *, compact=False):
    if compact:
        import lzma
        try:
            series = lzma.decompress(data, format=lzma.FORMAT_XZ)
        except lzma.LZMAError as exc:
            raise ValueError("Invalid compressed profile series") from exc
        if not stride or len(series) % stride:
            raise ValueError("Incomplete profile series")
        delta = transpose(series, len(series) // stride)
    else:
        delta = interleave(gzip.decompress(data))
    return frame_delta(delta, stride, decode=True)


def pack(run, dest, *, compact=False):
    """Freeze the joined view at a single published version. Originals stay intact."""
    dest = Path(dest)
    if run.snapshot is not None:
        raise ValueError("Source is already a packed snapshot")
    if dest.resolve().is_relative_to(run.root):
        raise ValueError("Choose a new directory outside the run")
    entry = run.describe()
    v = entry["version"]
    meta = run.read("frames.json",v)
    index = json.loads(meta)
    length = frame_size(index)
    raw = run.read("frames.f32",v)
    if len(raw) < length:
        raise ValueError("Truncated profile data")
    # A writer may already have appended the next unpublished frame.
    perf = run.read("perf.csv",v) if entry["perf"] else None
    if run.version() != v:
        raise ValueError("Run changed while packing")
    write_snapshot(dest,entry,meta,raw[:length],perf,compact=compact)


def write_snapshot(dest,entry,meta,raw,perf,*,compact):
    """Pack an immutable frame sequence and its matching optional performance table."""
    index = json.loads(meta)
    length = frame_size(index)
    if len(raw)!=length or len(index["frames"])!=entry["frames"]:
        raise ValueError("Mismatched snapshot dimensions")
    stride = fixed_stride(index)
    delta = frame_delta(raw,stride)
    if compact:
        import lzma
        if not stride:
            raise ValueError("Compact snapshots require two or more equal-sized frames")
        # Keep each byte's time series contiguous across all frames. Preset
        # 3 uses a 4 MiB dictionary and the fast match finder.
        layout, binary = SERIES, ARCHIVE
        payload = lzma.compress(transpose(delta,stride),preset=3)
    else:
        layout, binary = DELTA if stride else LAYOUT, BINARY
        payload = gzip.compress(planes(delta),compresslevel=6,mtime=0)
    output = {"frames.json":meta, binary:payload}
    if perf is not None:
        output["perf.csv"] = perf
    snapshot = dict(layout=layout, source={k:entry[k] for k in PUBLIC if k in entry},
                    raw_sha256=hashlib.sha256(raw[:length]).hexdigest(),
                    files={k:hashlib.sha256(data).hexdigest() for k,data in output.items()})
    dest.mkdir()
    for name,data in output.items():
        (dest/name).write_bytes(data)
    (dest/INDEX).write_text(json.dumps(snapshot,indent=2,allow_nan=False)+"\n")
    print(f"Saved {entry['frames']} frames in {dest} ({length:,} → {len(payload):,} profile bytes)")


def snapshot_index(root):
    path = root / INDEX
    if path.is_symlink():
        raise ValueError("Unexpected snapshot link")
    return path.read_bytes()


def check_snapshot_files(root, index):
    """Verify the exact file set and bytes pinned by the original index."""
    doc = json.loads(index)
    compact = doc["layout"] == SERIES
    binary, other = (ARCHIVE,BINARY) if compact else (BINARY,ARCHIVE)
    required = {"frames.json",binary}
    if (doc["layout"] not in (LAYOUT,DELTA,SERIES) or (root/other).exists()
            or set(doc["files"]) not in (required,required|{"perf.csv"})
            or (root/"perf.csv").exists() != ("perf.csv" in doc["files"])
            or (root/"frames.f32").exists()):
        raise ValueError("Invalid packed explorer layout")
    for name, digest in doc["files"].items():
        file = root / name
        if file.is_symlink():
            raise ValueError("Unexpected snapshot link")
        with file.open("rb") as stream:
            actual = hashlib.file_digest(stream,"sha256").hexdigest()
        if actual != digest:
            raise ValueError("Changed packed explorer file")
    return doc


def inspect_snapshot(root, *, index=None):
    doc = check_snapshot_files(root, snapshot_index(root) if index is None else index)
    compact = doc["layout"] == SERIES
    binary = ARCHIVE if compact else BINARY
    meta = json.loads((root/"frames.json").read_bytes())
    stride = fixed_stride(meta) if doc["layout"] != LAYOUT else 0
    if doc["layout"] != LAYOUT and not stride:
        raise ValueError("Delta layout requires equal frame sizes")
    raw = unpack((root/binary).read_bytes(),stride,compact=compact)
    if hashlib.sha256(raw).hexdigest() != doc["raw_sha256"] or len(raw) != frame_size(meta):
        raise ValueError("Invalid profile digest or shape")
    for kind in ("radiation","heat","ir","tracer","depth"):
        key = kind+"_replay_id"
        recorded = meta.get(key) if kind in ("ir","tracer","depth") else meta.get(kind+"_replay",{}).get("sha256")
        if key in doc["source"] and doc["source"][key] != recorded:
            raise ValueError("Snapshot replay identity differs from frame index")
    return {k:doc["source"][k] for k in PUBLIC if k in doc["source"]}, stride
