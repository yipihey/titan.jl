"""Check the two-stage balance and independently recompute the rate errors."""
import csv
from decimal import Decimal, localcontext
from math import fsum, inf, nextafter, ulp
from pathlib import Path
import unittest


ROOT = Path(__file__).resolve().parents[1]/"docs/verification/collapse-clock/front/precision"


def rows(file):
    with (ROOT/file).open() as f:
        return list(csv.DictReader(f))


class FrontPrecision(unittest.TestCase):
    def test_control_and_rows(self):
        work = rows("work.csv")
        self.assertEqual([r["label"] for r in work],["original","capped","tight","tighter"])
        self.assertEqual([float(r["tol"]) for r in work],[1e-6,1e-6,1e-7,1e-8])
        reference = {r["k"]:r for r in rows("../budget.csv") if r["bins"]=="1"}
        data = rows("balance.csv")
        self.assertEqual(len(data),32)
        for w in work:
            self.assertEqual(w["matched"],"true")
            self.assertEqual(w["dt"],work[0]["dt"])
            subset = [r for r in data if r["label"]==w["label"]]
            self.assertEqual([int(r["k"]) for r in subset],list(range(12,20)))
            for r in subset:
                self.assertEqual(r["tol"],w["tol"])
                b = reference[r["k"]]
                v = {key:float(val) for key,val in r.items() if key!="label"}
                self.assertEqual(v["x"]-float(b["x"]),v["delta_x"])
                self.assertEqual(v["T"]-float(b["T"]),v["delta_T"])
                if w["label"] in ("original","capped"):
                    self.assertEqual(v["delta_x"],0)
                    self.assertAlmostEqual(v["raw"],float(b["chemistry_x"]),places=14)
                # Integrated independent residuals advance m*x. Subtract
                # the mass defect times x0 to recover the fraction defect.
                gap = fsum((v["tr_error"],v["end_error"],-v["relative_mass_gap"]*(v["x"]-v["dx"])))
                self.assertAlmostEqual(gap,v["gap"],delta=4*ulp(1.0))
                self.assertAlmostEqual(gap,v["dx"]-v["adv"]-v["mix"]-v["raw"],delta=4*ulp(1.0))

    def test_decimal_reference(self):
        inputs, = rows("inputs.csv")
        probe = {r["k"]:r for r in rows("../sensitivity.csv") if r["field"]=="T"}
        data = rows("rates.csv")
        self.assertEqual([(int(r["step"]),int(r["k"])) for r in data],
                         [(i,j) for i in (701,705,706,734,775,800) for j in range(12,20)])
        with localcontext() as ctx:
            ctx.prec = 90
            for r in data:
                if r["step"] in ("705","706"):
                    self.assertEqual(r["hash"],inputs["start" if r["step"]=="705" else "stop"])
                if r["step"]=="706":
                    for key in ("neutral","electron","T"):
                        self.assertEqual(r[key],probe[r["k"]]["x" if key=="T" else key])
                a,b,l,K,u,v,s = (float(r[k]) for k in ("a","b","l","K","u","v","scale"))
                def rate(logk):
                    k = Decimal(logk).exp()
                    return (Decimal(a)**2-k*Decimal(b))*(Decimal(u)+Decimal(v)/k)
                base = rate(l)
                # Decimal(float) imports the exact binary64 value. Round
                # once after each multiply-add to emulate the Julia fmas.
                square = Decimal(a)**2
                hi = float(square)
                d = float(Decimal(hi)-Decimal(K)*Decimal(b))+float(square-Decimal(hi))
                trial = u*d+v*(d/K)
                old = float(r["neutral"])+float(r["electron"])
                self.assertEqual(s*trial,float(r["shared_s"]))
                self.assertEqual(s*old,float(r["original_s"]))
                for key,x in (("err_s",Decimal(old)),("shared_err_s",Decimal(trial)),
                              ("log_ulp_s",rate(nextafter(l,inf)))):
                    self.assertEqual(float(Decimal(s)*(x-base)),float(r[key]))


if __name__=="__main__":
    unittest.main()
