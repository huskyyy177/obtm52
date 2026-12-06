import gzip
import hashlib
import unittest

from boundary import inverse_perm
from excursion_probe import orbit,replay,tables
from global_bound import H_SIZE
from global_exceptions import run_layers,verified_exceptions,verify_small
import hard_depth20
from half_coset import TARGET,build_group
from half_tail import CERT,check_cert
from research import interface as q
from run import ROOT,read_json


class TailTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.states,cls.idx,cls.dist,cls.nexts=build_group()
        cls.data=gzip.decompress(CERT.read_bytes())
        cls.labels=check_cert(cls.data,cls.idx,cls.dist,cls.nexts)

    def test_replay_and_compressed_tail_coverage(self):
        r=read_json(ROOT/'results'/'half_tail.json')
        self.assertEqual(hashlib.sha256(self.data).hexdigest(),r['certificate_text_sha256'])
        self.assertEqual(len(self.states),TARGET);self.assertEqual(max(self.labels),13)
        self.assertEqual(sum(x>12 for x in self.labels),24)
        self.assertEqual(len(self.data.splitlines()),12998)
        with self.assertRaisesRegex(ValueError,'not a physical face word'):
            check_cert(b'Uw2\n',self.idx,self.dist,self.nexts)
        with self.assertRaisesRegex(ValueError,'exits K'):
            check_cert(b'U\n',self.idx,self.dist,self.nexts)

    def test_144_neighbors_and_orbit_ids(self):
        full={s for s,i in self.idx.items() if self.labels[i]>12};rot,_=tables()
        r=read_json(ROOT/'results'/'exact_half_tail.json')
        self.assertEqual(set.union(*(orbit(bytes(x['facelet_permutation']),rot) for x in r['rotation_inverse_orbits'])), full)
        half=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in (1,4,7,10,13,16)]
        self.assertTrue(all(q.apply(h,t) not in full for t in half for h in full))
        h=next(iter(full)); tainted=full|{q.apply(h,half[0])}
        self.assertFalse(all(q.apply(x,t) not in tainted for t in half for x in tainted))

    def test_false_frame_and_lower_bound_transfer(self):
        r=read_json(ROOT/'results'/'excursion_probe.json');row=next(x for x in r['cases'] if x['witness'])
        t=row['witness'];w=[q.parse(t[k]) for k in ('prefix','excursion','suffix')]
        h=bytes(row['representative']);h=inverse_perm(h) if t['rep_inverse'] else h
        self.assertEqual(replay(*w,h),t['free_frame']);self.assertEqual(sum(map(len,w)),12)
        with self.assertRaisesRegex(ValueError,'physical word replay'):replay(w[0],w[1],w[2][:-1],h)

    def test_exceptions_bfs_small_and_strict_global_flags(self):
        bad=verified_exceptions(self.states,self.idx,self.dist,self.nexts)
        self.assertEqual(len(bad),18)
        small=run_layers(3,bad);verify_small(self.states,bad,small)
        reference=read_json(ROOT/'results'/'global_exceptions.json')
        self.assertEqual(small,reference['layers'][:4])
        for name,k in (('52',7),('51',6)):
            out=reference['targets'][name];count=sum(r['distinct_cosets'] for r in reference['layers'][:k+1])
            self.assertEqual(out['boundary_states_certified'],count*TARGET)
            self.assertEqual(out['outside_this_certificate'],H_SIZE-count*TARGET)
            self.assertFalse(out['global_bound_proved'])

    def test_distinct_boundary_positives_and_negative_word(self):
        data=gzip.decompress((ROOT/'certificates'/'hard_depth20.tsv.gz').read_bytes())
        r=read_json(ROOT/'results'/'hard_depth20.json');self.assertEqual(hashlib.sha256(data).hexdigest(),r['certificate_text_sha256'])
        rows=data.splitlines();self.assertEqual(len(rows)-1,142456)
        fragment=b'\n'.join(rows[:15])+b'\n';self.assertEqual(sum(hard_depth20.verify(fragment).values()),14)
        with self.assertRaisesRegex(ValueError,'duplicate initial'):hard_depth20.verify(fragment+rows[1]+b'\n')
        cells=rows[1].split(b'\t'); cells[-1]=b'U'
        with self.assertRaisesRegex(ValueError,'incorrect physical'):hard_depth20.verify(rows[0]+b'\n'+b'\t'.join(cells)+b'\n')
