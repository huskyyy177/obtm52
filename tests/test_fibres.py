"""Regression checks for physical coset alignment and closure coverage."""
import copy
import json
import unittest

import fibre_coverage as cov
import fibre_orbits as orb
import inverse_centres
import slice_orbit
from boundary import inverse_perm
from boundary_fibres import subgroup_masks
from research import interface as q
from research.singmaster import facelets, listing
from run import ROOT, read_json

class FibreTests(unittest.TestCase):
    def test_all_positive_lifts_and_shallow_layers(self):
        cert=read_json(cov.CERT)
        r=cov.verify(cert)
        self.assertEqual(json.loads(json.dumps(r)),read_json(cov.REPORT))
        self.assertEqual(r['completely_covered_quotient_layers_at_19'],[1,4,50])
        self.assertEqual(r['complete_distinct_blocks_by_boundary_budget'],{18:1,19:71,20:87})

    def test_reject_wrong_coset_or_corrupt_solution(self):
        cert=read_json(cov.CERT);row=next(x for x in cert['blocks'] if x['tag']=='fr-complement')
        bad=copy.deepcopy(row);bad['witnesses'][0]['solution']='Rw';
        with self.assertRaisesRegex(ValueError,'physical boundary word'):cov.verify({'blocks':[bad]})
        bad=copy.deepcopy(row);bad['representative']='F U F';
        with self.assertRaisesRegex(ValueError,'wrong coset'):cov.verify({'blocks':[bad]})

    def test_cubie_printed_in_the_right_direction(self):
        w=q.parse("R U F2 D' L B2");z=cov.outer(w)
        self.assertEqual(facelets(listing(z)),z)
        self.assertNotEqual(listing(z),listing(inverse_perm(z)))
        mask=subgroup_masks();self.assertNotEqual(q.apply(mask,z),q.apply(mask,inverse_perm(z)))

    def test_global_coordinate_independent_fixed_edges(self):
        # Brute enumeration of all (M,f) for one axis-exchanging rotation.
        rot=q.FRAMES[1];p=bytes(q.apply(q.SYMBOLS,rot)[b[0]] for b in q.BLOCKS)
        pi,delta=orb.act_coord(p);self.assertTrue(delta)
        from itertools import combinations
        mids=[sum(1<<j for j in c) for c in combinations(range(12),4)]
        unchanged=[m for m in mids if orb.bitperm(m,pi)==m]
        fixed=sum(1 for f in range(4096) if f.bit_count()%2==0 for m in unchanged
                  if (orb.bitperm(f,pi)^(m^0xf00))==f)
        self.assertEqual(orb.fixed_edges(pi,delta),(len(unchanged),fixed))
        self.assertEqual(orb.audit(),read_json(ROOT/'results/fibre_orbits.json'))

    def test_complete_slice_orbit_and_non_three_cube_returns(self):
        r=slice_orbit.classify();self.assertEqual(json.loads(json.dumps(r)),read_json(ROOT/'results/slice_orbit.json'))
        self.assertEqual(sum(r['product_bfs_layers']),256*23760)
        self.assertEqual(r['legal_fraction_of_conjugates'],[4,6082560])
        self.assertTrue(all(x['edge_parity']!=x['corner_parity'] for x in r['returns'] if x['legal_outer_effect'] is None))

    def test_inversion_counterexample_and_all_centre_signatures(self):
        r=inverse_centres.audit();self.assertEqual(r,read_json(ROOT/'results/inverse_centres.json'))
        self.assertEqual(r['counterexample']['nearest_hamming_distance'],2)
        self.assertEqual(r['stabilizer_index'],1296)

if __name__=='__main__':unittest.main()
