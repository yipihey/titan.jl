"""Read fresh CSV output or its byte-preserving verification archive."""
import csv
import lzma
from pathlib import Path


def records(path):
    packed = path.with_suffix(path.suffix + ".xz")
    if packed.exists():
        if path.exists():
            raise ValueError(f"Ambiguous verification records for {path}")
        stream = lzma.open(packed, "rt", newline="")
    else:
        stream = path.open(newline="")
    with stream:
        yield from csv.DictReader(stream)


def rows(path):
    return list(records(path))


def contents(root):
    """Index both stored and freshly generated verification trees by logical name."""
    if not root.is_dir():
        raise NotADirectoryError(root)
    result = {}
    for path in root.rglob("*"):
        name = path.relative_to(root)
        if path.is_symlink():
            raise ValueError(f"Unexpected link {path}")
        if path.is_file() and path.name.endswith(".csv.xz"):
            name = name.with_suffix("")
        if name in result:
            raise ValueError(f"Ambiguous verification records for {name}")
        result[name] = path
    return result


def _reader(path):
    return lzma.open(path, "rb") if path.name.endswith(".csv.xz") else path.open("rb")


def compare(left, right):
    """Require byte equality after decompressing CSVs, including headers and line endings."""
    a, b = contents(left), contents(right)
    if a.keys() != b.keys():
        raise ValueError(f"Different entries: {sorted(a.keys() ^ b.keys())}")
    for name, path in a.items():
        if path.is_dir() and b[name].is_dir():
            continue
        with _reader(path) as x, _reader(b[name]) as y:
            while True:
                block = x.read(65536)
                if block != y.read(65536):
                    raise ValueError(f"Different contents: {name}")
                if not block:
                    break


if __name__ == "__main__":
    import sys
    compare(*map(Path, sys.argv[1:]))
