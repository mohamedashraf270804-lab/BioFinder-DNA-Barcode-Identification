from pathlib import Path
import csv
from functools import lru_cache

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'birds'


def rows(name):
    with (DATA / (name+'.csv')).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def dna(s):
    s = ''.join(s.upper().split())
    if not s or set(s)-set('ACGT'):
        raise ValueError('Expected nonempty DNA using only A, C, G and T.')
    return s


def fasta(text):
    records = {}
    key = None
    for line in text.lstrip('\ufeff').splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            key = line[1:].strip()
            if not key or key.split()[0] in records:
                raise ValueError('Missing or repeated FASTA identifier.')
            key = key.split()[0]
            records[key] = ''
        elif key is None:
            raise ValueError('Expected >identifier before DNA.')
        else:
            records[key] += line
    if not records:
        raise ValueError('No records.')
    return {k:dna(v) for k,v in records.items()}


@lru_cache(None)
def library(name):
    return fasta((DATA/(name+'.fasta')).read_text())


def distance_function(q):
    # Myers bit vectors encode vertical differences of one edit matrix column.
    masks = dict.fromkeys('ACGT',0)
    for i,c in enumerate(q):
        masks[c] |= 1 << i
    end = 1 << (len(q)-1) if q else 0

    def distance(r):
        if not q:
            return len(r)
        pos,neg,d = -1,0,len(q)
        for c in r:
            x = masks[c] | neg
            diagonal = (((x & pos)+pos)^pos) | x
            up = neg | ~(diagonal | pos)
            down = pos & diagonal
            d += bool(up & end)-bool(down & end)
            up = (up << 1) | 1
            neg = up & diagonal
            pos = (down << 1) | ~(up | diagonal)
        return d
    return distance


def align(q,r):
    # Needleman-Wunsch: match 0, mismatch and gap -1
    m = [[-j for j in range(len(r)+1)]]
    for i,a in enumerate(q,1):
        row = [-i]
        prev = m[-1]
        for j,b in enumerate(r,1):
            row.append(max(prev[j-1]-(a!=b),prev[j]-1,row[-1]-1))
        m.append(row)
    i,j = len(q),len(r)
    path,A,B = [],[],[]
    while i or j:
        path.append((i,j))
        if i and j and m[i][j]==m[i-1][j-1]-(q[i-1]!=r[j-1]):
            i,j = i-1,j-1
            a,b = q[i],r[j]
        elif i and m[i][j]==m[i-1][j]-1:
            i -= 1
            a,b = q[i],'-'
        else:
            j -= 1
            a,b = '-',r[j]
        A.append(a)
        B.append(b)
    gaps = A.count('-')+B.count('-')
    score = m[-1][-1]
    result = dict(A=''.join(A[::-1]),B=''.join(B[::-1]),score=score,
                  matches=len(A)+score,mismatches=-score-gaps,gaps=gaps)
    if max(len(q),len(r))<=16:
        result.update(matrix=m,path=path+[(0,0)])
    return result


def decision(best,gap,minimum=95,margin=1):
    if best < minimum:
        return 'Unknown'
    return 'Uncertain' if gap < margin else 'Identified'


def classify(q,refs,detail=False):
    q = dna(q)
    distance = distance_function(q)
    ranks = []
    for key,r in refs.items():
        d = distance(r)
        ranks.append(dict(id=key,d=d,sim=100*(1-d/max(len(q),len(r)))))
    ranks.sort(key=lambda x:(-x['sim'],x['id']))
    first = ranks[0]
    gap = first['sim']-ranks[1]['sim'] if len(ranks)>1 else None
    out = dict(top=ranks[:5],gap=gap,status=decision(first['sim'],gap or 0),
               count=len(refs),ties=sum(x['sim']==first['sim'] for x in ranks))
    if detail:
        out.update(align(q,refs[first['id']]))
        assert out['score']==-first['d']
    return out
