"""Pack Titan step archives in chronological order by table, without extraction."""
import argparse
import gzip
import hashlib
import lzma
from pathlib import Path, PurePosixPath
import re
import shutil
import tarfile
import tempfile


def order(item):
    # Successive copies of groups.csv have more in common than two
    # unrelated tables at the same step. Keep directories before files.
    parts = re.split(r"(\d+)", item.name)
    numeric = tuple(int(s) if i % 2 else s for i, s in enumerate(parts))
    return (item.isfile(), PurePosixPath(item.name).name if item.isfile() else "", numeric)


def manifest(archive):
    """Identify every ordinary file by path and hash, including zero-length files."""
    contents = {}
    for m in archive:
        path = PurePosixPath(m.name)
        if (not (m.isfile() or m.isdir()) or path.is_absolute() or ".." in path.parts
                or path in contents or m.issparse()):
            raise ValueError(f"Unsupported or repeated archive member {m.name!r}")
        digest = None
        if m.isfile():
            with archive.extractfile(m) as data:
                digest = hashlib.file_digest(data, "sha256").digest()
        contents[path] = (m.type, m.size, m.mode, digest)
    return contents


def write_tables(archive, dst):
    # CSV records have variable lengths, with no fixed alignment of
    # decimal digits to byte positions. Use a single position context.
    filters = [dict(id=lzma.FILTER_LZMA2, preset=6, pb=0)]
    with lzma.LZMAFile(dst, "wb", filters=filters) as compressed:
        with tarfile.open(fileobj=compressed, mode="w|") as output:
            for m in sorted(archive.getmembers(), key=order):
                if m.isdir():
                    output.addfile(m)
                else:
                    with archive.extractfile(m) as data:
                        output.addfile(m, data)


def repack(source, target):
    # Seek on disk so only archive headers and hashes grow with the run.
    with tempfile.TemporaryFile() as raw:
        reader = gzip.open if source.suffix == ".gz" else lzma.open
        with reader(source, "rb") as stream:
            shutil.copyfileobj(stream, raw)
        raw.seek(0)
        with tarfile.open(fileobj=raw, mode="r:") as archive:
            expected = manifest(archive)
            if not expected:
                raise ValueError("Empty input archive")
            dst = target.open("xb")
            try:
                with dst:
                    write_tables(archive, dst)
                with tarfile.open(target, "r|xz") as check:
                    if manifest(check) != expected:
                        raise ValueError("Output differs from original")
            except BaseException:
                target.unlink()
                raise
    return len(expected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Existing .tar.xz or .tar.gz file")
    parser.add_argument("target", type=Path, help="New .tar.xz file")
    args = parser.parse_args()
    count = repack(args.source, args.target)
    print(f"{count} members verified, {args.source.stat().st_size} -> {args.target.stat().st_size} bytes")
