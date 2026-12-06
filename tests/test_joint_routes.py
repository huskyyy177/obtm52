"""Regression tests for rotated equal-length reduction words and aligned HTM balls."""
from copy import deepcopy
import unittest

import joint_routes as joint
from formal.export_joint_routes import render as render_lean
from run import ROOT,read_json
from fibre_coverage import digest


class JointRouteTests(unittest.TestCase):
    def test_geometry_and_lean_are_bound_to_the_same_catalogue(self):
        cert=read_json(joint.CERT)
        _,routes=joint.read_routes(cert)
        self.assertEqual(len(routes),117)
        self.assertEqual(digest(t.hex() for _,_,_,t in routes),
                         read_json(joint.SURVEY)['entries'][3]['whole']['effects_sha256'])
        for name,text in zip(('JointRouteWords.lean','JointRouteCertificates.lean'),render_lean()):
            self.assertEqual((ROOT/'formal'/name).read_text(encoding='utf8'),text)
        bad=deepcopy(cert);bad['routes'][1]['outer']='U'
        with self.assertRaisesRegex(ValueError,'symbolic action'): joint.read_routes(bad)

    def test_complete_three_move_enumeration_and_lifted_templates(self):
        shallow=joint.shallow_routes(); self.assertEqual(shallow,read_json(joint.SUFFIXES))
        self.assertEqual([r['raw_by_classification']['rigid'] for r in shallow['shells']],[3,34,341])
        self.assertEqual(shallow['published_last_three'],{'depth16_effects1':20,'depth15_effects1':3})
        shells=joint.transport_shells(); self.assertEqual(shells,read_json(ROOT/'results/joint_shell_transport.json'))
        self.assertEqual([len(s['templates']) for s in shells],[1,3,24])
        self.assertEqual([sum(t['raw_classes_assigned'] for t in s['templates']) for s in shells],[3,34,356])

    def test_exact_complements_and_wrong_tail(self):
        cert=read_json(joint.CERT)
        self.assertEqual(joint.audit(cert),read_json(joint.REPORT))
        bad=deepcopy(cert); hole=bad['coverage'][0]['hole_witnesses'][0];hole['tail']=''
        with self.assertRaisesRegex(ValueError,'physical tail replay'): joint.audit(bad)
        bad=deepcopy(cert);bad['coverage'][0]['hole_witnesses'].pop()
        with self.assertRaisesRegex(ValueError,'incomplete hole inventory'): joint.audit(bad)

    def test_translated_h_subgroups_with_every_exception(self):
        report=joint.translated_blocks(read_json(joint.FAMILY))
        self.assertEqual(report,read_json(ROOT/'results/joint_translates.json'))
        self.assertEqual([(r['stage_depth'],r['tail_budget'],r['entry_cosets']) for r in report['totals']],
                         [(15,17,6),(15,18,74),(15,19,381),(16,17,206),(16,18,2107),(16,19,11324)])
        self.assertEqual(sum(r['extra_physical_words'] for r in report['by_entry']),4574)

    def test_partial_superflip_never_counts_an_open_state(self):
        cert=read_json(ROOT/'certificates/joint_superflip_17.json')
        result=joint.audit_partial(cert)
        self.assertEqual(result,read_json(ROOT/'results/joint_superflip_17.json'))
        self.assertEqual(result['covered']+result['open'],19508428800)
        bad=deepcopy(cert);bad['open_sha256']='0'*64
        with self.assertRaisesRegex(ValueError,'outstanding'): joint.audit_partial(bad)

    def test_whole_third_shell_covers_all_raw_coordinates(self):
        got=joint.shell_layer_coverage(); self.assertEqual(got,read_json(ROOT/'results/joint_shell_coverage.json'))
        self.assertEqual([got['totals'][str(b)]['raw_full_blocks'] for b in (20,21,22)],[0,356,1971])
        self.assertTrue(all(r['budgets']['21']['full']>=1 for r in got['representatives']))
        catalog=joint.shell_five_catalogue();self.assertEqual(catalog,read_json(ROOT/'results/joint_shell_five.json'))
        self.assertEqual(sum(catalog['by_length'].values()),1262)

    def test_paid_template_returns_and_singly_represented_carriers(self):
        self.assertEqual(joint.shell_four(read_json(ROOT/'certificates/joint_shell_four.json')),
                         read_json(ROOT/'results/joint_shell_four.json'))
        self.assertEqual(joint.shell_block_audit(read_json(ROOT/'certificates/joint_shell_blocks.json')),
                         read_json(ROOT/'results/joint_shell_blocks.json'))
        self.assertEqual(joint.transfer_to_subsets(read_json(ROOT/'certificates/joint_H17_blocks.json'),
                         read_json(joint.FAMILY)),read_json(ROOT/'results/joint_H17_blocks.json'))

    def test_all_published_entrances(self):
        report=joint.audit_family(read_json(joint.FAMILY));self.assertEqual(report,read_json(joint.FAMILY_REPORT))
        self.assertEqual(report['entry_counts_by_uniform_budget']['52'],23)
        self.assertEqual(report['global_52'],'OPEN')

if __name__=='__main__': unittest.main()
