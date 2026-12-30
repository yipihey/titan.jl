import unittest

from line_replay import paired


class LineReplay(unittest.TestCase):
    def setUp(self):
        self.ref = dict(step="205",mode="original",count="13167",different="0",scale_erg_s="1")
        self.new = dict(self.ref,mode="current",different="2454")
        self.held = dict(self.ref,mode="original_continuum")
        self.log = '(step = 205, sha = "'+'1'*64+'", background = false, extinction = false, emission = false, exact_frozen = true)'

    def test_match(self):
        row, = paired([self.ref],[self.new,self.held],[self.log],[205])
        self.assertEqual(row[2]["frozen_equal"],"true")
        self.assertEqual(row[3][1]["different"],"2454")

    def test_missing_or_inconsistent(self):
        for data in ([self.new], [self.held,self.new], [self.new,self.held,self.new],
                     [self.new,dict(self.held,different="1")],
                     [dict(self.new,scale_erg_s="nan"),self.held]):
            with self.assertRaises(ValueError):
                list(paired([self.ref],data,[self.log],[205]))
        with self.assertRaises(ValueError):
            list(paired([self.ref],[self.new,self.held],[self.log],[189]))
