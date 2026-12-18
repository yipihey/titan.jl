"""Lossless step archive packing, including arbitrary binary checkpoints."""
from io import BytesIO
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch

from repack_steps import repack


class RepackSteps(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.source = Path(directory.name) / "source.tar.xz"
        self.target = self.source.with_name("smaller.tar.xz")

    def write(self, rows, mode="w:xz"):
        with tarfile.open(self.source, mode) as archive:
            for name, data in rows:
                member = tarfile.TarInfo(name)
                if data is None:
                    member.type = tarfile.DIRTYPE
                    archive.addfile(member)
                else:
                    member.size = len(data)
                    archive.addfile(member, BytesIO(data))

    def test_roundtrip(self):
        records = [("test/step-10/a.csv", b"1,1.0000000000000002\n"),
                   ("test/step-10/state.h5", bytes(range(256))),
                   ("test/step-2/a.csv", b""), ("test/", None)]
        self.write(records)
        self.assertEqual(repack(self.source, self.target), len(records))
        with tarfile.open(self.target) as archive:
            self.assertEqual(archive.getnames(), ["test", records[2][0], records[0][0], records[1][0]])
            for name, data in records[:-1]:
                self.assertEqual(archive.extractfile(name).read(), data)
        original = self.source.read_bytes()
        for path in (self.source, self.target):
            with self.assertRaises(FileExistsError):
                repack(self.source, path)
        self.assertEqual(self.source.read_bytes(), original)

    def test_gzip_input(self):
        self.source = self.source.with_suffix(".gz")
        data = b"step,s\r\n1,-1e-200\r\n"
        self.write([("candidate/stages.csv",data)], "w:gz")
        self.assertEqual(repack(self.source, self.target), 1)
        with tarfile.open(self.target, "r:xz") as archive:
            self.assertEqual(archive.extractfile("candidate/stages.csv").read(), data)

    def test_ambiguous_or_unsafe(self):
        for rows in [[("a", b"x"), ("a", b"y")], [("../a", b"z")]]:
            self.write(rows)
            with self.assertRaises(ValueError):
                repack(self.source, self.target)
            self.assertFalse(self.target.exists())

    def test_failed_write_leaves_source_intact(self):
        self.write([("a.csv", b"1.0")])
        before = self.source.read_bytes()
        with patch("repack_steps.write_tables", side_effect=OSError("short write")):
            with self.assertRaises(OSError):
                repack(self.source, self.target)
        self.assertFalse(self.target.exists())
        self.assertEqual(self.source.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
