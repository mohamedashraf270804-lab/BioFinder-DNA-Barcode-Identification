from core import *
from random import Random
from time import perf_counter
from collections import Counter
import sys, json

out = ROOT/'results'
def write(name,data):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w = csv.DictWriter(f,data[0])
        w.writeheader()
        w.writerows(data)


def run():
    metadata = rows("records")
    rng = Random(10)
    def random_seq(n):
        return ''.join(rng.choices('ACGT',k=n))
    def mutate(seq,kind,n):
        s = list(seq)
        for i in sorted(rng.sample(range(len(s)),n),reverse=True):
            if kind=='Deletion':
                s.pop(i)
            elif kind=='Insertion':
                s.insert(i,random_seq(1))
            else:
                s[i]=rng.choice('ACGT'.replace(s[i],''))
        return ''.join(s)
    refs = {}
    for group in 'ABC':
        s = random_seq(100)
        for i in range(4):
            refs[group+str(i)] = mutate(s,'Substitution',i*3)
    refs.update(T1='A'*100,T2='A'*98+'CC')
    (out/'synthetic.fasta').write_text(''.join(f'>{k}\n{s}\n' for k,s in refs.items()))
    records = []
    def test(kind,n,key,q,db,expected):
        start = perf_counter()
        result = classify(q,db,True)
        elapsed = perf_counter()-start
        best = result['top'][0]
        ids = [x['id'] for x in result['top']]
        known = bool(expected)
        records.append(dict(group=kind,edits=n,key=key,expected=expected,predicted=ids[0],
            distance=best['d'],similarity=best['sim'],gap=result['gap'],status=result['status'],
            top1=int(expected==ids[0]) if known else '',top5=int(expected in ids) if known else '',
            seconds=round(elapsed,6),sequence=q))
    for k,s in refs.items():
        test('Baseline',0,k,s,refs,k)
        for kind in ['Substitution','Insertion','Deletion']:
            for n in [1,3,5,8,12]:
                for i in range(5):
                    test(kind,n,k,mutate(s,kind,n),refs,k)
    for i in range(30):
        test('Absent',0,i,random_seq(100),refs,'')
    test('Tie',1,'midpoint','A'*99+'C',refs,'')
    write('synthetic',records)
    syn = records
    records = []
    answers = {r['query']:r for r in rows('answers')}
    db = library('reference')
    counts = Counter()
    for k,q in library('queries').items():
        a = answers[k]
        group = 'Duplicate' if q in db.values() else 'Distinct'
        assert int(a['identical_to_a_reference'])==(group=='Duplicate')
        if counts[group]>=12:
            continue
        counts[group]+=1
        expected = next(r['accession'] for r in metadata if r['role']=='reference' and r['taxon']==a['taxon'])
        test(group,0,k,q,db,expected)
    write('real',records)
    def summary(data,field):
        table=[]
        for name in dict.fromkeys(x[field] for x in data):
            g=[x for x in data if x[field]==name]
            if field=='distance':
                g=[x for x in g if x['expected']]
            if not g: continue
            def rate(fn):
                return round(100*sum(map(fn,g))/len(g),2)
            table.append(dict(series=name,N=len(g),Top1=rate(lambda x:x['top1']) if g[0]['expected'] else '-',
                Top5=rate(lambda x:x['top5']) if g[0]['expected'] else '-',
                Identified=rate(lambda x:x['status']=='Identified'),Unknown=rate(lambda x:x['status']=='Unknown'),
                Uncertain=rate(lambda x:x['status']=='Uncertain'),ms=round(sum(x['seconds'] for x in g)*1000/len(g),3)))
        return table
    tables={'Synthetic controls':summary(syn,'group'),'Real samples':summary(records,'group'),
            'Nearest distance':sorted(summary(syn,'distance'),key=lambda x:x['series'])}
    for kind in ['Substitution','Insertion','Deletion']:
        tables[kind]=summary([x for x in syn if x['group']==kind],'edits')
    conf=Counter((x['expected'],x['predicted']) for x in syn if x['expected'])
    write('confusion',[dict(actual=a,predicted=b,count=n) for (a,b),n in conf.items()])
    (out/'tables.json').write_text(json.dumps(tables))
    print(tables['Synthetic controls'],tables['Real samples'])

if __name__=='__main__':
    if '--all' in sys.argv:
        from full_run import run as evaluate_every_query
        evaluate_every_query()
    else:
        run()
