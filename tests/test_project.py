import unittest
from itertools import product
from collections import Counter
from core import *
from app import photo, catalog, credits, api

class Checks(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(fasta('>one tag\nac\ng\n>b\nt'),{'one':'ACG','b':'T'})
    def test_bad_fasta(self):
        for s in ['','>x\n','>\nA','A','>a\nA\n>a\nC']:
            self.assertRaises(ValueError,fasta,s)
    def test_valid(self):
        self.assertEqual(dna('ac gt'),'ACGT')
    def test_invalid(self):
        for s in ['  ','AN','1','T-']:
            self.assertRaises(ValueError,dna,s)
    def test_identity(self):
        self.assertEqual(align('ACT','ACT')['matches'],3)
    def test_gap(self):
        self.assertEqual(align('ACGT','AGT')['B'],'A-GT')
    def test_known(self):
        self.assertEqual(distance_function('GATTACA')('GCATGCT'),4)
    def test_crosscheck(self):
        seq=[''.join(p) for n in range(4) for p in product('ACGT',repeat=n)]
        for a in seq:
            f=distance_function(a)
            for b in seq:
                r=align(a,b)
                self.assertEqual(f(b),-r['score'])
                self.assertEqual(r['A'].replace('-',''),a)
                self.assertEqual(r['B'].replace('-',''),b)
    def test_similarity(self):
        self.assertEqual(classify('ACT',{'x':'ACGT'})['top'][0]['sim'],75)
    def test_ranking(self):
        self.assertEqual(classify('A',{'x':'C','y':'A'})['top'][0]['id'],'y')
    def test_tie(self):
        self.assertEqual(classify('A',{'x':'A','y':'A'})['status'],'Uncertain')
    def test_unknown(self):
        self.assertEqual(classify('A',{'x':'C','y':'G'})['status'],'Unknown')
    def test_missing(self):
        self.assertEqual(photo('missing.jpg'),'')
    def test_data(self):
        meta={x['accession']:x for x in rows('records')}
        answers={x['query']:x for x in rows('answers')}
        ref,q=library('reference'),library('queries')
        self.assertEqual((len(meta),len(catalog),len(ref),len(q),len(credits)),(2618,1270,1270,1348,424))
        self.assertEqual(set(q),set(answers))
        self.assertEqual(set(ref),set(catalog))
        self.assertEqual(set(ref)|{x['accession'] for x in answers.values()},set(meta))
        counts=Counter(x['taxon'] for x in meta.values())
        for k,s in q.items():
            x=answers[k]
            r=meta[x['accession']]
            self.assertEqual((r['taxon'],int(r['length'])),(x['taxon'],len(s)))
            self.assertEqual(int(x['identical_to_a_reference']),int(s in ref.values()))
        for k,s in ref.items():
            r=catalog[k]
            self.assertEqual((int(r['length']),int(r['samples'])),(len(s),counts[r['taxon']]))
        self.assertEqual({r['photo'] for r in catalog.values() if r['photo']},set(credits))
        self.assertEqual({f.name for f in (DATA/'img').iterdir()},{Path(k).name for k in credits})
        for name in ['reference','queries']:
            self.assertTrue(library('demo_'+name).items()<=library(name).items())

    def test_complete_evaluation(self):
        import json
        with (ROOT/'results/full.csv').open() as f:
            all_rows=list(csv.DictReader(f))
        by_key={r['key']:r for r in all_rows}
        self.assertEqual(len(all_rows),1348)
        self.assertEqual(set(by_key),set(library('queries')))
        with (ROOT/'results/real.csv').open() as f:
            for r in csv.DictReader(f):
                for field in ['predicted','status','distance','top1','top5','expected']:
                    self.assertEqual(r[field],by_key[r['key']][field])
        for g in json.loads((ROOT/'results/full.json').read_text())['groups']:
            subset=[r for r in all_rows if g['group'] in ('All',r['group'])]
            self.assertEqual(len(subset),g['N'])
            self.assertEqual(sum(int(r['top1']) for r in subset),g['Top1'])
            self.assertEqual(sum(int(r['top5']) for r in subset),g['Top5'])
            for status in ['Identified','Unknown','Uncertain']:
                self.assertEqual(sum(r['status']==status for r in subset),g[status])

    def test_full_lookup(self):
        result=api(dict(op='run',demo=False,q=library('queries')['Q0009']))
        self.assertEqual(result['count'],1270)
        self.assertEqual(result['status'],'Uncertain')
        self.assertEqual(result['top'][0]['id'],'JQ176308.1')
