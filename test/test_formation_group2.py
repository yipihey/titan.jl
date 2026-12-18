"""Cancellation and coefficient changes near a representable group energy."""
from math import nextafter, inf
import unittest

from check_formation_group2 import balance, response, C_LIGHT
from check_formation_atomic import transition


def case(trial,high,tail=0.,opacity=1.):
    storage = high-1+tail
    exchange = C_LIGHT*(opacity-1)+C_LIGHT*opacity*storage
    return dict(name="sample",step=624.,j=2.,k=1.,combined=1.,dt=1.,seconds=1.,
                trial=trial,high=high,tail=tail,old=1.,old_tail=0.,mass=1.,V=1.,theta=1.,
                mean=high,opacity=opacity,emiss=C_LIGHT,lines=0.,stream=0.,advection=0.,
                wk=0.,edge_div=0.,xch_g=exchange,rad_tr_g=storage,residual=exchange+storage)


class OpticalBalance(unittest.TestCase):
    def test_level_and_field_increments(self):
        # Initial rate (2 - 1) and final rate (4*2 - 2*3).
        # Changing the populations first gives 4 - 2 at fixed light.
        row = dict(photon=1.,rate=1.,ratio=1.,atten=1.,upper=2.,lower=1.,stim=0.,
                   absorb=1.,dL=1.,next_upper=4.,next_lower=2.,next_stim=1.,
                   next_absorb=3.,next_dL=2.)
        self.assertEqual(transition(row),(1,1,0,0))
        row.update(next_absorb=4.,next_dL=0.)
        self.assertEqual(transition(row),(-1,1,-2,0))
        row.update(next_dL=1.)
        with self.assertRaisesRegex(ValueError,"Line power"):
            transition(row)

    def test_small_low_word(self):
        row = case("base",1.,2.**-54)
        self.assertEqual(row["mean"],1.)
        self.assertEqual(balance(row)["exact"],row["residual"])
        row.update(xch_g=0.,residual=row["rad_tr_g"])
        with self.assertRaises(ValueError):
            balance(row)

    def test_variable_opacity(self):
        r = response([case("base",1.,2.**-54),case("local",1.),
                      case("lower",nextafter(1.,0.)),case("upper",nextafter(1.,inf),opacity=2.)])
        self.assertEqual(r["new_residual"],0.)
        self.assertEqual(r["lower_response"],0.)
        self.assertEqual(r["upper_response"],C_LIGHT*nextafter(1.,inf))

    def test_overlapping_words(self):
        with self.assertRaisesRegex(ValueError,"Invalid remainder"):
            balance(case("base",1.,2.**-51))
