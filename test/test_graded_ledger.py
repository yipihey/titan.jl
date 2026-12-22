import sys
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_ledger import audit,read,verify

ROOT = Path(__file__).resolve().parents[1]/"docs/verification/collapse-clock/ledger"


class LedgerTests(unittest.TestCase):
    def test_replay(self):
        summaries = list(audit(ROOT))
        self.assertEqual(summaries,read(ROOT/"summary.csv"))
        self.assertEqual(len(summaries),6)

    def test_corrupt_shell_and_balance(self):
        t = read(ROOT/"terms.csv")[0]
        c = read(ROOT/"488.csv")[0]
        rows = read(ROOT/"shells.csv")[:101]
        for change in (dict(k=3),dict(mid=1e45),dict(nu=3),dict(up=0),dict(radiation=float("nan"))):
            with self.assertRaises(ValueError):
                verify(t,c,[dict(rows[0],**change),*rows[1:]])
        with self.assertRaises(ValueError):
            verify(dict(t,internal=-t["internal"]),c,rows)


if __name__=="__main__":
    unittest.main()
