"""Check archived Newton exits and scales. Pass RUN PIN for full ledger checks."""
import csv
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

repo = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(repo/"scripts"))
from cloud_exit_balance import exits, measure, records

archive = repo/"docs/verification/z19-gravity-time/recovery/exits"


class ExitTest(unittest.TestCase):
    def test_replay(self):
        for k,stages in [(175,2),(178,4)]:
            data = exits(archive/str(k),1e-6)
            self.assertGreaterEqual(len(data),stages)
            self.assertEqual(set(data),set(range(1,len(data)+1)))

    def test_corruption(self):
        with tempfile.TemporaryDirectory() as scratch:
            folder = Path(scratch)
            for name in ("exits","solves","gas"):
                shutil.copyfile(archive/"175"/(name+".csv"),folder/(name+".csv"))
            for name,key in [("exits",k) for k in ("norm","step","cap","gas_scale","branch")]+[
                    ("gas","ratio"), ("gas","gas_erg"), ("gas",None)]:
                with self.subTest(name=name,key=key):
                    path = folder/(name+".csv")
                    original = path.read_bytes()
                    rows = list(records(path))
                    if key:
                        rows[-1][key] = "-1"
                    else:
                        rows.pop()
                    with path.open("w") as f:
                        writer = csv.DictWriter(f,fieldnames=rows[0])
                        writer.writeheader()
                        writer.writerows(rows)
                    with self.assertRaises(ValueError):
                        exits(folder,1e-6)
                    path.write_bytes(original)

    def test_ledger(self):
        if len(args)!=2:
            self.skipTest("Requires Run 60 and verified prefix")
        result = [r for k in (175,178) for r in measure(*args,archive/str(k),k)]
        self.assertEqual([{k:str(v) for k,v in row.items()} for row in result],
                         list(records(archive/"checked.csv")))


if __name__=="__main__":
    args = list(map(Path,sys.argv[1:]))
    unittest.main(argv=sys.argv[:1])
