"""Check paired observations, including the rows of rejected trials."""
import csv
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

repo = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(repo/"scripts"))
from cloud_energy_compare import paired, records

root = repo/"docs/verification/z19-gravity-time"
probe = root/"recovery/projection/energy"
trace = root/"recovery/exits"


class EnergyProbe(unittest.TestCase):
    def test_replay(self):
        for folder,anchors,table in [(trace,(175,178),"exits"),
                                     (root/"retries/stages",(139,150),"stages")]:
            rows = [r for k in map(str,anchors) for r in paired(folder/k,probe/k)]
            self.assertEqual([{k:"" if v is None else str(v) for k,v in r.items()} for r in rows],
                             list(records(probe/f"{table}.csv")))

    def test_bad_observation(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"175"
            shutil.copytree(probe/"175",path)
            file = path/"energy.csv.rows.csv"
            rows = list(records(file))
            for edit in [dict(trial="2"),dict(gas_before="1"),dict(gas_after="nan"),None]:
                with self.subTest(edit=edit):
                    with file.open("w",newline="") as out:
                        writer = csv.DictWriter(out,fieldnames=rows[0])
                        writer.writeheader()
                        if edit:
                            writer.writerow(rows[0]|edit)
                        writer.writerows(rows[1:])
                    with self.assertRaises(ValueError):
                        list(paired(trace/"175",path))


if __name__=="__main__":
    unittest.main()
