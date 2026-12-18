"""The archived Run 66 and newly generated stage logs share a reader."""
import lzma
from pathlib import Path
import tempfile
import unittest

from check_hot_stages import stages


class StageTables(unittest.TestCase):
    def test_plain_and_archived(self):
        data = ("call,shell,group\r\n" + "".join(
            f"{call},{k},{g}\r\n" for call in (1,2)
            for k in range(1,101) for g in range(2,7))).encode()
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)/"stages.csv"
            packed = path.with_suffix(".csv.xz")
            path.write_bytes(data)
            expected = list(stages(path))
            self.assertEqual([i for i,cells in expected],[1,2])
            payload = lzma.compress(data)
            packed.write_bytes(payload)
            with self.assertRaisesRegex(ValueError,"Ambiguous"):
                list(stages(path))
            path.unlink()
            self.assertEqual(list(stages(path)),expected)
            packed.write_bytes(payload[:-1])
            with self.assertRaises(EOFError):
                list(stages(path))


if __name__=="__main__":
    unittest.main()
