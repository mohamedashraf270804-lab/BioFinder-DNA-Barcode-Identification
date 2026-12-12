import json, sys, webbrowser, random
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from time import perf_counter
from core import ROOT, DATA, rows, library, dna, fasta, align, classify, lru_cache

credits = {x['image']:x for x in rows('credits')}
names = {x['scientific_name']:x for x in rows('birds')}


def photo(path):
    return path if path in credits and (DATA/path).is_file() else ''


catalog = {}
for rec in rows('records'):
    if rec['role']=='reference':
        bird = names[rec['taxon']]
        image = photo(bird['image'])
        catalog[rec['accession']] = dict(**rec,common=bird['common_name'],
            samples=bird['samples'],photo=image,credit=credits.get(image,{}))


@lru_cache(64)
def search(q,mode):
    return classify(q,library(mode+'reference'),True)


def api(x):
    op = x['op']
    mode = 'demo_' if x.get('demo') else ''
    if op=='init':
        return dict(full=json.loads((ROOT/"results/full.json").read_text()),birds=catalog,queries=len(library('queries')),
            demo=len(library('demo_reference')),lengths=[len(s) for k in ('reference','queries')
            for s in library(k).values()],tables=json.loads((ROOT/'results/tables.json').read_text()))
    if op=='example':
        queries = library(mode+'queries')
        key = random.choice(list(queries)) if x.get('random') else next(iter(queries))
        return '>'+key+'\n'+queries[key]
    if op=='ref':
        return library('reference')[x['id']]
    if op=='parse':
        raw=x['raw'].lstrip('\ufeff \n\r\t')
        batch=fasta(raw) if raw.startswith('>') else {'Manual':dna(raw)}
        if any(len(q)>2000 for q in batch.values()):
            raise ValueError('Use up to 2,000 bases per barcode.')
        return list(batch.items())
    if op=='align':
        a,b=dna(x['a']),dna(x['b'])
        if max(len(a),len(b))>16:
            raise ValueError('Matrix limit is 16 bases per string.')
        return align(a,b)
    if op=='run':
        q=dna(x['q'])
        if len(q)>2000:
            raise ValueError('Sequence too long.')
        start=perf_counter()
        return dict(search(q,mode),seconds=round(perf_counter()-start,4))
    raise ValueError('Invalid operation')


class Handler(BaseHTTPRequestHandler):
    def send(self,data,kind='application/json',status=200):
        self.send_response(status)
        self.send_header('Content-Type',kind)
        self.send_header('Content-Length',str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        path=self.path[1:]
        if not path:
            self.send((ROOT/'index.html').read_bytes(),'text/html; charset=utf-8')
        elif path in credits:
            self.send((DATA/path).read_bytes(),'image/jpeg')
        else:
            self.send_error(404)

    def do_POST(self):
        try:
            n=int(self.headers.get('Content-Length',0))
            if self.headers.get('Content-Type')!='application/json' or n>4000000:
                raise ValueError('Use a JSON request under 4 MB.')
            response=api(json.loads(self.rfile.read(n)))
            self.send(json.dumps(response).encode())
        except (ValueError,KeyError,AttributeError,TypeError) as e:
            self.send(json.dumps(str(e)).encode(),status=400)


if __name__=='__main__':
    server=ThreadingHTTPServer(('127.0.0.1',8765),Handler)
    print('Open http://127.0.0.1:8765   Ctrl+C to quit')
    if '--quiet' not in sys.argv:
        webbrowser.open('http://127.0.0.1:8765')
    server.serve_forever()
