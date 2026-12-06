import unittest
from research.entrance_inventory import unrank
from research.replay import deposit
from research.return_geometry import sphere_reps
from research.layout_variants import detail
from research import interface as q, phase2 as p, junction as j
from run import read_json,ROOT
import gzip,json,itertools


class TerminalCertificates(unittest.TestCase):
    def test_complete_miss_sets_and_outer_shell(self):
        import terminal_layers as cover
        r=cover.audit()
        self.assertEqual((r['depth12']['representatives'],r['depth11_detour']['representatives']),(17470,24290))
        self.assertEqual([v['percent_lower_truncated_6'] for v in r['whole_cube']],['19.439153','47.703247','78.589591','99.185588'])
        remaining=r['whole_cube'][-1]['classes_by_minimum_depth'][-2]
        self.assertEqual(remaining[1]-remaining[3],3399180126324)

    def test_changing_entry_preserves_lift_index(self):
        from stage_rescue import terminal_data,obligations,CERT
        obs,groups=obligations(terminal_data());cert=json.loads(gzip.decompress(CERT.read_bytes()))
        by={}
        for i,rank,variant,*word in cert['entry_words']:by.setdefault((i,rank),[]).append(word)
        key=next(k for k in sorted(obs) if len(by[k[:2]])>1)
        i,rank,u,v=key;ax,b,c,sign=obs[key];d=p.FULL^ax^b
        halves=(c,deposit(p.SPLITS[u],b),deposit(p.SPLITS[v],d));axes=(ax,b,d)
        pairs=unrank(rank);base=[0]*24
        for t,(left,right) in enumerate(pairs):base[left]=t;base[right]=t+12
        if p.parity(base)!=sign:
            x,y=pairs[0];base[x],base[y]=base[y],base[x]
        for word in by[i,rank]:
            expected=detail(obs[key],u,v,rank,word);axis=ax
            for m in word:axis=p.CW[m](axis)
            frame={255:(24,35),65280:(18,29),p.RL:()}[axis];steps=(*word,*frame)
            sourceC=list(range(24));sourceW=list(range(24));corner_delta=0
            for m in steps:
                sourceC=[sourceC[p.CP[m].index(k)] for k in range(24)]
                sourceW=[sourceW[p.WP[m].index(k)] for k in range(24)]
                corner_delta^=m%3!=1
            wings=[base[u] for u in sourceW];idx=0
            for perm in itertools.permutations(range(3)):
                for swaps in itertools.product(range(2),repeat=3):
                    full=[]
                    for slot in sourceC:
                        group=next(k for k,mask in enumerate(axes) if mask>>slot&1)
                        full.append(perm[group]+3*((1^(halves[group]>>slot&1))^swaps[group]))
                    for bit in [0,1]:
                        e,centre=q.stage3_parts(wings,full,bit^corner_delta)
                        edge=sum(x<<(4*k) for k,x in enumerate(j.unrank_edge(e)))
                        self.assertEqual((edge,centre),expected[idx]);idx+=1
            self.assertEqual(idx,96)
