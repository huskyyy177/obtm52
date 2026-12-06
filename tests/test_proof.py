import copy
import gzip
import hashlib
import json
import subprocess
import tempfile
import unittest
from pathlib import Path

import audit
import example
import run
import scope
from research import phase2 as ph
from research.replay import case_from_row

ROOT=Path(__file__).resolve().parents[1]
def result(name):
    return json.loads((ROOT/'results'/name).read_text(encoding='ascii'))


class ProofTests(unittest.TestCase):
    def test_move_models(self):
        self.assertEqual(list(ph.CP),audit.CP); self.assertEqual(list(ph.WP),audit.EP)
        for m in range(36):
            inv=m-m%3+2-m%3
            for table in (ph.CP,ph.WP):
                self.assertEqual([table[inv][i] for i in table[m]],list(range(24)))
        self.assertEqual(len(scope.turns()),24)

    def test_28_move_bfs_and_negative_certificate(self):
        goods,sizes=ph.good_masks(4)
        self.assertEqual(sizes,[6,18,270,3654,45646]); self.assertEqual(goods,audit.good4())
        neg=result('fixed_endpoint.json'); audit.check_negative(goods,neg)
        self.assertEqual(ph.witness_report(goods,sizes),neg)
        neg['missed_matching'][0]=neg['missed_matching'][1]
        with self.assertRaises(ValueError): audit.check_negative(goods,neg)

    def test_literal_parity_of_cuts(self):
        pairs=result('fixed_endpoint.json')['missed_matching']
        for p in (0,1):
            expected=set()
            for t in range(2048):
                w=[ab[t>>i&1] for i,ab in enumerate(pairs)]+[ab[1-(t>>i&1)] for i,ab in enumerate(pairs)]
                if audit.sign(w)==p: expected.add(ph.norm(sum(1<<j for j in w[:12])))
            self.assertEqual(expected,set(ph.legal_cuts(pairs,p))); self.assertEqual(len(expected),1024)

    def test_invalid_word_even_with_new_hash(self):
        rec=copy.deepcopy(result('families.json')[0])
        words=gzip.decompress((ROOT/'certificates'/(rec['id']+'.tsv.gz')).read_bytes())
        damaged=words.replace(b'\n0\t',b'\n0\t36\t',1)
        with self.assertRaisesRegex(ValueError,'hash'): audit.bitmap(rec,damaged,{})
        rec['words_sha256']=hashlib.sha256(damaged).hexdigest()
        with self.assertRaisesRegex(ValueError,'invalid word'): audit.bitmap(rec,damaged,{})

    def test_deliberately_uncovered_matching_is_not_certified(self):
        # Cover every balanced cut EXCEPT all legal cuts of this actual matching.
        # Even with an enormous coverage fraction, this must fail.
        exe=run.binary('audit_matching'); bits=bytearray(int(v.bit_count()==12) for v in range(1<<23))
        self.assertEqual(bits.count(1),1352078)
        missing=set(ph.legal_cuts([(i,i+12) for i in range(12)]))
        for h in missing: bits[h]=0
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/'cover.bin'; path.write_bytes(bits)
            p=subprocess.run([exe,path],capture_output=True,text=True)
            self.assertEqual(p.returncode,2); self.assertEqual(p.stdout.split(),['1024','1024'])
            bits[missing.pop()]=1; path.write_bytes(bits)
            p=subprocess.run([exe,path],capture_output=True,text=True,check=True)
            self.assertEqual(p.stdout.split(),['1023'])

    def test_catalog_and_scope(self):
        self.assertEqual(run.digest(run.DATA.read_bytes()),run.L12_SHA)
        with tempfile.TemporaryDirectory() as td:
            out=Path(td); exe=run.binary('axis_tail')
            subprocess.run([exe,run.DATA,out],check=True)
            self.assertEqual(run.read_json(out/'axis_tail.json'),result('axis_tail.json'))
            self.assertEqual(scope.summary(result('families.json'),out/'joint12.tsv'),result('scope.json'))
            with self.assertRaises(ValueError): case_from_row(out/'joint12.tsv',0,0,1)
            truncated=out/'truncated.tsv'; truncated.write_bytes(b'dense_id\torbit_weight\n35661318\t48\n')
            proc=subprocess.run([exe,truncated,out/'incomplete'],capture_output=True)
            self.assertNotEqual(proc.returncode,0)

    def test_direct_numbered_wing_replay(self):
        pairs=result('fixed_endpoint.json')['missed_matching']
        for rec in result('families.json'):
            r=example.solve(rec,pairs)
            self.assertTrue(r['phase3_entry_checked']); self.assertLessEqual(r['counted_moves'],16)
            ep=r['final_wing_permutation']; self.assertEqual(audit.sign(ep),0)
            self.assertEqual(len({n%12 for n in ep[:12]}),12)
            self.assertEqual(sum(n>=12 for n in ep[:12])%2,0)


if __name__=='__main__': unittest.main()
