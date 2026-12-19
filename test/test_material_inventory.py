"""Check the shell 32 integral against the material and chemistry replays."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from check_material_inventory import inventory, mass_rates, terms
from compare_projection_window import save
from test_accretion_retry import REPORT
from verification_csv import compare, rows


ROOT=REPORT/"material/replay"


class MaterialInventory(unittest.TestCase):
    def test_uniform_fraction_with_mass_gain(self):
        stage=dict(stage="be",h=2,storage=1,adv=1,mix=0,chem=0,res=0)
        result=terms([stage],8,0.5,12,0.5)
        self.assertTrue(all(value==0 for value in result.values()))

    def test_chemistry_replay(self):
        raw=REPORT/"graded/raw"
        known=ROOT/"chemical"
        with TemporaryDirectory() as tmp:
            out=Path(tmp)/"out"
            inventory(raw,raw,out,[1,2],saved=known/"endpoints.csv")
            compare(known,out)
        outer=rows(REPORT/"material/flux.csv")[-1]
        rates=rows(known/"rates.csv")[0]
        self.assertEqual(float(outer["mdot_g_s"]),float(rates["outer_original"]))
        self.assertEqual(float(outer["graded_g_s"]),float(rates["outer_graded"]))

    def test_material_replay(self):
        known=ROOT/"material"
        with TemporaryDirectory() as tmp:
            out=Path(tmp)/"out"
            inventory(ROOT/"raw",REPORT/"graded/raw",out,[0,1,2],saved=known/"endpoints.csv")
            compare(known,out)
        before=rows(ROOT/"chemical/endpoints.csv")[0]
        self.assertEqual(before,rows(known/"endpoints.csv")[0])
        self.assertEqual(before["name"],"start")
        for row in rows(ROOT/"work.csv"):
            self.assertGreater(float(row["min_free"]),0)
            self.assertEqual(int(row["be"]),0)

    def test_changed_endpoint(self):
        raw=REPORT/"graded/raw"
        states=rows(ROOT/"chemical/endpoints.csv")
        with self.assertRaises(ValueError):
            mass_rates(dict(states[0],mass_g=1))
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"changed.csv"
            states[-1]["fraction"]="0.5"
            save(path,states)
            with self.assertRaisesRegex(ValueError,"Stage does not match"):
                inventory(raw,raw,Path(tmp)/"out",[1,2],saved=path)
