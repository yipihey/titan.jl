"""Read fresh CSV output or its byte-preserving verification archive."""
import csv
import lzma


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
