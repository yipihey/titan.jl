from math import log, sqrt
import unittest
from competing import gas_term, reweight


class CompetingPeaks(unittest.TestCase):
    def test_crossover(self):
        self.assertEqual(reweight(.8,.3,2),.4)
        self.assertEqual(reweight(.8,.3,4),.3)
        self.assertEqual(reweight(.8,.8,4),.8)
        for values in ((.8,.9,2),(.8,.2,.5),(.8,float("nan"),2)):
            with self.assertRaises(ValueError):
                reweight(*values)

    def test_log_stage(self):
        g = 2-sqrt(2.)
        value = (1-g)/3*(1/g+1/(1-g))*log(2.)
        p = dict(material_family="x",material_component=2,material_k=2,material_value=value,rtol=1.)
        stages = [{"x_chem_2":[0.,x]} for x in (.05,.15,.05)]
        self.assertEqual(gas_term(p,stages),[.05,.15,.05])
        stages[1]["x_chem_2"][1] = .14
        with self.assertRaises(ValueError):
            gas_term(p,stages)
