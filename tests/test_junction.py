import copy
import importlib.util
import random
import unittest
from pathlib import Path

from junction import CERT, RESULT, verify, verify_identity, verify_quarters
from junction_obstruction import entries, oriented_alphabets
from research import interface as q, junction as j
from research.junction_domain import global_quarter_domain
from run import ROOT, read_json


class JunctionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = read_json(CERT)
        cls.tables = j.move_tables()

    def test_tables_on_legal_lifts_and_ranking(self):
        rng=random.Random(9081)
        for e in [0,j.NE-1,*[rng.randrange(j.NE) for _ in range(100)]]:
            self.assertEqual(j.rank_edge(j.unrank_edge(e)),e)
        # Absolute stickers, including corner parity. No shared edge unranking in this oracle.
        for r in self.data['stage_anchors'][::4]:
            y=q.act(q.I,q.inverse(q.parse(r['word'])))
            for i,m in enumerate(q.S3):
                self.assertEqual(j.transition(*r['coord'],i,self.tables),q.stage3_coord(q.act(y,(m,))))

    def test_legal_quarter_and_invalid_quarter(self):
        row=self.data['identities'][0]
        y=q.act(q.I,q.inverse(q.parse(row['anchor']))); m=q.parse(row['solution'])[0]
        self.assertEqual(j.quarter_landing(*row['coord'],m),q.stage3_coord(q.act(y,(m,))))
        with self.assertRaises(ValueError): j.quarter_landing(1040693,19189,3)
        self.assertEqual(global_quarter_domain()['either_face'],4707763200)

    def test_corrupt_outer_effect_or_frame(self):
        row=self.data['identities'][0]
        for key,new in [('outer_effect',''),('rotation',[1,1]),('solution','R')]:
            bad={**row,key:new}
            with self.assertRaises(ValueError): verify_identity(bad)

    def test_tampered_quarter_and_duplicate_signed_case(self):
        rows=read_json(ROOT/'certificates'/'junction_quarters.json')
        with self.assertRaisesRegex(ValueError,'duplicate'):verify_quarters([rows[0],rows[0]],self.tables)
        bad=copy.deepcopy(rows[0]);bad[-1]=bad[-1].rsplit(' ',1)[0]+' U'
        with self.assertRaisesRegex(ValueError,'replay'):verify_quarters([bad],self.tables)

    def test_complete_certificate_and_scope(self):
        result=verify(self.data);self.assertEqual(result,read_json(RESULT))
        self.assertEqual(result['global_52'],'OPEN')
        self.assertEqual(result['quarter_entry_experiment']['distinct_inputs_by_total_budget'],{'14':18,'15':375})

    def test_short_excursion_frames(self):
        row=read_json(ROOT/'results'/'junction_obstruction.json');anchor=q.parse(row['stage_anchor']['word'])
        frames=oriented_alphabets();self.assertEqual(len(frames),3)
        for case in row['runs'].values():
            x=q.act(q.I,q.inverse(anchor)+q.parse(case['rewind']))
            for k in (0,1):
                land,stats=entries(x,k,frames)
                self.assertEqual({**stats,'distinct_raw_landings':len(land)},case['layers'][k])
            self.assertEqual(case['hits'],[])

    def test_lean_catalogue_generated_from_same_words(self):
        spec=importlib.util.spec_from_file_location('export_junction',ROOT/'formal'/'export_junction.py')
        mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
        text=(ROOT/'formal'/'JunctionCertificates.lean').read_text(encoding='utf8')
        self.assertEqual(mod.render(self.data['identities']),text)


if __name__=='__main__': unittest.main()
