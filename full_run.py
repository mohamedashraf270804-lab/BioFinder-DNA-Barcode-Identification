"""Evaluate every real query independently of the synthetic controls."""
import csv, json, sys, subprocess
from time import perf_counter
from core import ROOT, library, rows, decision, distance_function
from evaluate import write, out

def run(exe=None):
    db=library('reference')
    queries=library('queries')
    start=perf_counter()
    if exe:
        payload='\n'.join([str(len(db)),str(len(queries)),*db.values(),*queries.values()])
        lines=subprocess.check_output([exe],text=True,input=payload).splitlines()
        assert len(lines)==len(queries)
    predictions=[]
    for i,(key,q) in enumerate(queries.items()):
        fn=distance_function(q)
        if exe:
            seconds,*values=lines[i].split()
            distances=list(map(int,values))
        else:
            tick=perf_counter()
            distances=[fn(r) for r in db.values()]
            seconds=perf_counter()-tick
        assert len(distances)==len(db)
        scores=[(100*(1-d/max(len(q),len(db[k]))),k,d) for k,d in zip(db,distances)]
        scores.sort(key=lambda row:(-row[0],row[1]))
        sim,best,d=scores[0]
        gap=sim-scores[1][0]
        if exe:
            assert fn(db[best])==d
            if i%200==0:
                assert distances==[fn(r) for r in db.values()]
        predictions.append(dict(key=key,predicted=best,distance=d,similarity=sim,gap=gap,
            status=decision(sim,gap),ties=sum(x[0]==sim for x in scores),
            candidates=' '.join(x[1] for x in scores[:5]),scan_seconds=float(seconds)))
    elapsed=perf_counter()-start
    # All predictions are final before labels become available.
    answers={x['query']:x for x in rows('answers')}
    ref={x['taxon']:x['accession'] for x in rows('records') if x['role']=='reference'}
    for r in predictions:
        a=answers[r['key']]
        expected=ref[a['taxon']]
        assert int(a['identical_to_a_reference'])==int(r['distance']==0)
        r.update(group='Duplicate' if r['distance']==0 else 'Distinct',expected=expected,
            top1=int(expected==r['predicted']),top5=int(expected in r['candidates'].split()))
    write('full',predictions)
    summary=[]
    for label in ['All','Distinct','Duplicate']:
        g=[x for x in predictions if label=='All' or x['group']==label]
        accepted=[x for x in g if x['status']=='Identified']
        summary.append(dict(group=label,N=len(g),Top1=sum(x['top1'] for x in g),
            Top5=sum(x['top5'] for x in g),Identified=len(accepted),
            Correct=sum(x['top1'] for x in accepted),Uncertain=sum(x['status']=='Uncertain' for x in g),
            Unknown=sum(x['status']=='Unknown' for x in g),Tied=sum(x['ties']>1 for x in g)))
    report=dict(engine='C++ and Python' if exe else 'Python',wall_seconds=round(elapsed,3),groups=summary)
    (out/'full.json').write_text(json.dumps(report,indent=2))
    print(report)

if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else None)
