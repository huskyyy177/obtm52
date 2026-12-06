from copy import deepcopy
import gzip
import json
import unittest

import shell_returns
import shell_uniform
import signed_h
from formal.export_signed_h import render as signed_lean
from formal.export_shell_returns import render
from run import ROOT, read_json


class UniformShellTests(unittest.TestCase):
    def test_all_four_six_step_catalogues(self):
        stats = shell_returns.audit()
        self.assertEqual(sum(stats['effects_beyond_anchor_ball'].values()),139)
        self.assertEqual((ROOT/'formal/ShellReturns.lean').read_text(encoding='utf8'),render())

    def test_every_seed_and_source_layer(self):
        note = shell_uniform.audit()
        upstream = read_json(ROOT/'data/global_source.json')['layers']
        self.assertEqual([r['raw'] for r in note['shells']],[r['raw'] for r in upstream[:10]])
        self.assertEqual(note['verified_seed_count'],19092)
        self.assertEqual(note['shells'][9]['uniform_coordinates_with_worst_prefix'],
                         {'52':887733,'51':122748,'50':11680,'49':1168,'48':68})
        for row in note['shells']:
            self.assertEqual(sum(row['certified_reduction_cost'].values()),row['raw'])

    def test_signed_h_exception_separation_and_coverage(self):
        stats=signed_h.audit()
        self.assertEqual(stats,read_json(signed_h.REPORT))
        self.assertEqual(stats['checked_neighbours'],1056)
        self.assertEqual(stats['shell3_full_blocks'],{'50':0,'51':1804,'52':22555})
        self.assertEqual((ROOT/'formal/SignedH.lean').read_text(encoding='utf8'),signed_lean())

    def test_reject_wrong_coordinate_and_wrong_effect(self):
        doc=json.loads(gzip.decompress(shell_uniform.CERT.read_bytes()))
        one=deepcopy(doc['seeds'][0]); effect=doc['outer'][one[3]];one[3]=0
        changed=deepcopy(one);changed[0]^=1
        with self.assertRaisesRegex(ValueError,'coordinate mismatch'):
            shell_uniform.verify_seeds({'outer':[effect],'seeds':[changed]})
        with self.assertRaisesRegex(ValueError,'sticker identity'):
            shell_uniform.verify_seeds({'outer':[effect+' U'],'seeds':[one]})
