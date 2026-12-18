import lzma
from pathlib import Path
import tempfile
import unittest

from verification_csv import compare, rows


class VerificationCSV(unittest.TestCase):
    def test_mixed_tree(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = (Path(tmp)/name for name in ("plain", "packed"))
            for root in a, b:
                (root/"data").mkdir(parents=True)
                (root/"other").write_bytes(b"\xfe\0")
            source = a/"data/t.csv"
            raw = b"x,y\r\n1,2\r\n" * 10000
            source.write_bytes(raw)
            with self.assertRaises(ValueError):
                compare(a, b)
            packed = b/"data/t.csv.xz"
            packed.write_bytes(lzma.compress(raw))
            compare(a, b)
            compare(b, a)
            source.write_bytes(raw[:-2]+b"\n")
            with self.assertRaises(ValueError):
                compare(a, b)
            duplicate = packed.with_suffix("")
            duplicate.write_bytes(raw)
            with self.assertRaises(ValueError):
                compare(a, b)
            with self.assertRaises(ValueError):
                rows(duplicate)


if __name__ == "__main__":
    unittest.main()
