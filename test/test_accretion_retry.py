"""Check source conservation, the shared H budget and rejected work."""
from pathlib import Path
import tempfile
import unittest

from check_accretion_retry import attempts, inventory, main, read, transport


REPORT=Path(__file__).resolve().parents[1]/"docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/retry"
RAW=REPORT/"raw"


class RetryTest(unittest.TestCase):
    def test_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"out"
            main(RAW,out)
            for name in ("onset","attempts","transport","faces"):
                self.assertEqual(read(out,name),read(REPORT,name))

    def test_shared_H(self):
        data=read(RAW,"cloud")
        self.assertEqual(inventory(data)[0],2333)
        self.assertIsNone(inventory(read(RAW,"fine"))[0])
        row=data[2333]
        self.assertGreater(1-float(row["hp"])-float(row["h2"]),0)
        self.assertLess(float(row["free"]),0)
        row["hd"]="0"
        with self.assertRaises(ValueError):
            inventory(data)

    def test_transport(self):
        row=read(RAW,"be")[0]
        terms=transport(row)
        self.assertGreater(terms["incoming"],1)
        self.assertGreater(terms["adv"],terms["delta"])
        self.assertLess(terms["chem"],0)
        for key in ("hd","mix_left","advection","residual"):
            with self.assertRaises(ValueError):
                transport(dict(row,**{key:"0"}))

    def test_retries(self):
        solves=list(attempts(RAW/"result"))
        failed=[r for r in solves if r["converged"]=="false"]
        self.assertEqual(sum(r["gmres"] for r in failed),445)
        self.assertEqual(sum(r["trials"] for r in failed),707)
        self.assertEqual([r["last_eq"] for r in failed],["43","19","19"])
