import copy
import json
import random
import unittest

import audit
import boundary
import global_bound as g
import half_coset
import hard_probe
from research import interface as q
from run import ROOT, read_json


class InterfaceTests(unittest.TestCase):
    def test_moves_and_proper_frames(self):
        g.check_last_step()
        for m,p in enumerate(q.P):
            self.assertEqual(q.act(q.I,(m,)+q.inverse((m,))),q.I)
            for slots,tab in ((q.CENTERS,audit.CP),(q.WINGS,audit.EP)):
                for j,v in enumerate(slots):
                    i=next(i for i,s in enumerate(q.STICKERS) if s[0]==v)
                    self.assertEqual(q.STICKERS[p.index(i)][0],slots[tab[m][j]])
        for r in q.FRAMES: self.assertEqual(q.normalize(q.apply(q.SYMBOLS,r)),bytes(range(54)))
        self.assertIsNone(q.normalize(q.act(q.SYMBOLS,(q.WIDE2,))))

    def test_all_36_words_through_three_without_cpp_pruning(self):
        start=q.act(q.SYMBOLS,(q.WIDE2,)); got={}
        def dfs(x,depth):
            h=q.normalize(x)
            if h is not None: got[h]=min(depth,got.get(h,4))
            if depth<3:
                for p in q.P: dfs(q.apply(x,p),depth+1)
        dfs(start,0)
        self.assertEqual(got,{h:len(w) for h,w in boundary.get_returns(3).items()})

    def test_checked_external_routes_are_not_a_full_census(self):
        src=g.load_source(); records=src['sample_routes']
        self.assertEqual(g.check_fixed_routes(records),{15:3,16:20})
        self.assertEqual(sum(r['raw'] for r in src['layers']),7041323520000)
        changed=copy.deepcopy(records[:1]); changed[0]['c']^=1
        with self.assertRaisesRegex(ValueError,'lift replay'): g.check_fixed_routes(changed)
        changed=copy.deepcopy(records[:1]); changed[0]['word']=changed[0]['word'].rsplit(' ',1)[0]+' U'
        with self.assertRaisesRegex(ValueError,'stage-3 word'): g.check_fixed_routes(changed)

    def test_true_shortcut_for_every_colouring_and_corruption(self):
        rv=q.parse('R2 L2 F2 B2 Uw2'); ou=q.parse('R2 F2 R2 F2 B2 R2 F2 L2')
        h=q.normalize(q.act(q.SYMBOLS,ou)); v=q.act(q.SYMBOLS,(q.WIDE2,)+rv)
        self.assertEqual(q.normalize(v),h)
        # Pointwise symbolic identity must also hold for a noncommuting lift.
        residual=q.act(q.FACE,q.parse("D2 L' B U' R")); a=q.act(residual,(q.WIDE2,)+rv); b=q.act(residual,ou)
        self.assertTrue(any(q.apply(a,r)==b for r in q.FRAMES))
        bad=[{'return':q.spell(rv),'outer':q.spell(ou[:-1])}]
        with self.assertRaisesRegex(ValueError,'incorrect return'): g.verified_macros(bad)

    def test_prefix_budget_and_incomplete_inputs(self):
        b=q.outer_ball(2); root=bytes(range(54)); zero={root:(1,(q.WIDE2,))}
        self.assertTrue(g.branch_check(b,2,zero,21)['all_proved_by_prefix_test'])
        r=g.branch_check(b,2,zero,19)
        self.assertEqual([(i['residual_htm_distance'],i['allowed_return_cost']) for i in r['branches']],
                         [(19,2),(20,1)])
        self.assertTrue(all(i['unresolved']==243 for i in r['branches']))
        del b[root]
        with self.assertRaisesRegex(ValueError,'incomplete prefix ball'): g.branch_check(b,2,zero,20)

    def test_full_global_experiment(self):
        cat,out=g.experiment()
        self.assertEqual(cat,read_json(ROOT/'certificates'/'boundary_macros5.json'))
        self.assertEqual(json.loads(json.dumps(out)),read_json(ROOT/'results'/'global_bound.json'))
        self.assertEqual(len(cat['improving_macros']),587)
        self.assertEqual(out['targets']['51']['global_status'],'UNPROVED')
        self.assertEqual(out['targets']['52']['global_status'],'UNPROVED')

    def test_right_coset_and_noncommuting_distance(self):
        group,idx,dist,_=half_coset.build_group()
        moves=lambda s:q.normalize(q.act(q.SYMBOLS,q.parse(s)))
        h=moves('U2'); gamma=moves('U2 R2')
        self.assertEqual(dist[idx[q.apply(h,gamma)]],1)
        self.assertEqual(dist[idx[q.apply(gamma,h)]],3)
        k=half_coset.coset_normalizer(group); b=q.outer_ball(2); rng=random.Random(274)
        reps=[moves('U'),moves('U R'),moves("F' D R")]
        for x in reps:
            for h in rng.sample(group,30): self.assertEqual(k(q.apply(h,x)),k(x))
        ks={k(x) for x in b}
        refs=half_coset.distinct_right_cosets(list(b.values()),idx)
        self.assertEqual(len(ks),len(refs))
        self.assertEqual(ks,{k(x) for _,x in refs})

    def test_full_half_coset_experiment(self):
        r=half_coset.experiment()
        self.assertEqual(json.loads(json.dumps(r)),read_json(ROOT/'results'/'half_cosets.json'))
        self.assertFalse(r['global_certificate'])
        self.assertEqual(r['total_right_cosets']*half_coset.TARGET,g.H_SIZE)

    def test_literal_hard_examples_no_hard_list_required(self):
        r=read_json(ROOT/'results'/'hard_probe.json'); self.assertFalse(r['global_certificate'])
        self.assertEqual(r['tests_counted_with_multiplicity'],sum(r['best_upper_bound_found_histogram'].values()))
        for n,w in r['examples'].items(): hard_probe.verify_example(int(n),w)
        w=copy.deepcopy(r['examples']['19']); w['boundary_solution']=w['boundary_solution'].rsplit(' ',1)[0]+' L'
        with self.assertRaisesRegex(ValueError,'replay fails'): hard_probe.verify_example(19,w)


if __name__=='__main__': unittest.main()
