from decimal import Decimal
import unittest
from math import factorial, prod

from run import ROOT, read_json
import matching_global as matching
import prefix_joint


class WholeCubeTests(unittest.TestCase):
    def test_three_axes_agree_on_all_depth_endpoints(self):
        r=prefix_joint.audit();self.assertEqual(sum(r['one_axis_layers']),331292911950)
        rows=r['best_of_three_axes'];self.assertEqual(rows[-1]['centre_parity_remaining'],268528)
        self.assertEqual(rows[3]['centre_parity_covered'],49303955780838)
        for row in rows:
            self.assertEqual(row['visible_states_covered']*r['all_centre_parity_layouts'],
                             r['whole_cube_positions']*row['centre_parity_covered'])

    def test_matching_moments_and_full_cube_denominator(self):
        stats=matching.audit();self.assertEqual(stats,read_json(matching.REPORT))
        self.assertEqual(stats['perfect_matchings'],prod(range(1,24,2)))
        fractions=[Decimal(z['fraction_numerator'])/Decimal(z['fraction_denominator']) for z in stats['whole_cube_lower_bounds']]
        self.assertEqual(fractions,sorted(fractions))
        self.assertTrue(Decimal('.88375723')<fractions[-1]<Decimal('.88375724'))
        self.assertTrue(Decimal('.68450600')<fractions[-2]<Decimal('.68450601'))
        self.assertEqual(stats['moments'][6]['layers'][-1],9044007)

    def test_physical_entrance_shells_and_bounds(self):
        import entrance_shells as e
        r=e.audit();self.assertEqual([c['representatives'] for c in r['centre_shells']],[9,41,406,4421])
        self.assertEqual([c['maximum_unresolved'] for c in r['centre_shells']],[2884,751,465,236])
        self.assertEqual([c['all_pairings_covered'] for c in r['centre_shells']],[2,29,363,3900])
        self.assertEqual([a['percent_truncated_6'] for a in r['global_lower_coverage']],
                         ['19.439142','47.703176','78.589372','99.185096'])
        for row in r['global_lower_coverage']:
            self.assertEqual(row['visible_states_certified_at_least']+row['visible_states_unaccounted_at_most'],r['visible_states'])

    def test_matching_ranks_and_actual_example(self):
        import entrance_shells as e
        from research.entrance_inventory import transport, unrank
        from research import phase2 as p
        for rank in (0, 1, 226342471, 1067604517, e.MATCHINGS-1):
            self.assertEqual(transport(rank,range(24)),rank)
            self.assertEqual(sorted(v for pair in unrank(rank) for v in pair),list(range(24)))
        example=e.read_json(e.REPORT)['nine_turn_example']
        cuts=set(p.legal_cuts(unrank(example['covered_rank']),example['centre'][-1]));self.assertEqual(len(cuts),1024)
        self.assertIn(example['initial_cut'],cuts)
        self.assertNotIn(example['initial_cut'],set(p.legal_cuts(unrank(example['covered_rank']),1-example['centre'][-1])))

    def test_single_cut_and_parity_obstruction(self):
        self.assertEqual(matching.pair_lower(1,[0]*13),factorial(12)//2)
        self.assertEqual(matching.overlap_by_size(12,7),0)
        self.assertEqual(matching.overlap_by_size(12,4),factorial(4)*factorial(8)//2)
