"""Compare classroom rules on the saved synthetic controls."""
from evaluate import out, write
from core import csv,decision

def sweep():
    with (out/'synthetic.csv').open() as f:
        data=list(csv.DictReader(f))
    result=[]
    for minimum in (90,95,98):
        for margin in (0.1,1,2):
            def status(x):
                return decision(float(x['similarity']),float(x['gap']),minimum,margin)
            accepted=[x for x in data if x['expected'] and status(x)=='Identified']
            result.append(dict(minimum=minimum,margin=margin,accepted=len(accepted),
                errors=sum(x['top1']=='0' for x in accepted),
                rejected_absent=sum(x['group']=='Absent' and status(x)=='Unknown' for x in data),
                ambiguous=sum(x['group']=='Tie' and status(x)=='Uncertain' for x in data)))
    write('thresholds',result)

if __name__=='__main__':
    sweep()
