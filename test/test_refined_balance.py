from copy import deepcopy
import unittest

from check_refined_balance import check_terms, outer_response


class RefinedBalance(unittest.TestCase):
    def setUp(self):
        key = dict(step=240,bins=8,seq=3)
        self.cells = [dict(**key,k=k,tr_gas=0.,bdf_gas=0.,tr_line=0.,bdf_line=0.,
                           change=0.,storage=0.,mass_gap_g=0.) for k in range(1,101)]
        self.cells[0].update(tr_gas=-2.,bdf_gas=3.,tr_line=-4.,bdf_line=5.,
                             change=-5.,storage=-6.)
        self.cells[1].update(tr_gas=1.,bdf_gas=-2.,tr_line=7.,bdf_line=-1.,
                             change=2.,storage=4.)
        self.t = dict(**key,gas=0.,gas_abs=8.,tr_line=3.,tr_held=3.,bdf_line=4.,
                      bdf_held=4.,held_erg=7.,escaped_erg=8.,line=1.,dgas=-3.,
                      gas_store=-1.,radiation=-1.,rad_store=0.,momentum=0.,gravity=3.,
                      remainder=0.,imbalance=2.,mass_gap_g=0.)

    def test_signed_heating_and_cooling(self):
        check_terms(self.t,self.cells)

    def test_nested_grid_requires_all_199_shells(self):
        extra = [dict(self.cells[-1],k=k) for k in range(101,200)]
        check_terms(self.t,self.cells+extra,nz=199)
        with self.assertRaisesRegex(ValueError,"Unmatched shells"):
            check_terms(self.t,self.cells+extra[:-1],nz=199)

    def test_outer_spacing_and_cancellation(self):
        row = dict(k=99,tr_gas=-7.,bdf_gas=7.,tr_spacing=4.,bdf_spacing=2.,
                   same_T=0,same_rho=1,change=4.,storage=5.,store_gap=-1.,
                   product_gap=-2.,lower_delta=0.,upper_delta=0.)
        result = outer_response([dict(k=90),row])
        self.assertEqual(result["outer_gas"],0.)
        self.assertEqual(result["outer_abs"],14.)
        self.assertEqual(result["outer_nearest_abs"],2.)
        self.assertEqual(result["outer_flat"],1)
        self.assertEqual(result["outer_fixed_T"],0)
        with self.assertRaises(ValueError):
            outer_response([dict(row,tr_spacing=0.)])

    def test_rejects_missing_or_duplicate_shell(self):
        for cells in (self.cells[:-1],self.cells[:-1]+self.cells[:1]):
            with self.assertRaises(ValueError):
                check_terms(self.t,cells)

    def test_rejects_skipped_cancellation_and_wrong_stage(self):
        cells = deepcopy(self.cells)
        cells[0]["tr_line"] += 1.
        cells[0]["bdf_line"] -= 1.
        with self.assertRaises(ValueError):
            check_terms(self.t,cells)
        with self.assertRaises(ValueError):
            check_terms(dict(self.t,mass_gap_g=1.),self.cells)
        for key in ("gas_abs","line","gas_store","imbalance"):
            with self.assertRaises(ValueError):
                check_terms(dict(self.t,**{key:0.}),self.cells)
