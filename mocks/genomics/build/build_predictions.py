"""predictions.sqlite: the SIFT and PolyPhen-2 (HumVar) predictions of Ensembl for the proteins of the cancer genes. The dump does
not say which protein a matrix belongs to, but the cells of the original amino acids are empty: they give its sequence. Only the changes
that a single nucleotide can cause are kept, to make the file smaller."""
import gzip, mmap, os, re, sqlite3, sys, zlib, collections
from multiprocessing import Pool
raw, genes_file, ens, out = sys.argv[1:5]; F = f'{raw}/pfp/all'; AA = {a: i for i, a in enumerate('ACDEFGHIKLMNPQRSTVWY')}
E = {b'0': b'\0', b'n': b'\n', b't': b'\t', b'r': b'\r', b'Z': b'\x1a', b'b': b'\b'}; ESC = re.compile(rb'\\(.)', re.S)
def proteins():
    by_len, cur, seq = collections.defaultdict(list), None, []
    genes = set(open(genes_file).read().split()); want = {p for p, s, c in sqlite3.connect(ens).execute('select t.protein, g.symbol, g.canonical = t.id from transcript t join gene g on g.id = t.gene where t.protein is not null') if s in genes}
    def end():
        if cur:
            s = ''.join(seq).rstrip('*')
            if s and all(c in AA or c in 'XU' for c in s): by_len[len(s)].append((cur, s))
    for l in gzip.open(f'{raw}/Homo_sapiens.GRCh37.pep.all.fa.gz', 'rt'):
        if l[0] == '>':
            end(); cur = l[1:].split()[0].split('.')[0]; cur = cur if cur in want else None; seq = []
        else: seq.append(l.strip())
    end(); return by_len
def matches(m, s):
    ff = known = 0
    for i, a in enumerate(s):
        if a not in AA: continue
        o = 3 + i * 40
        if m[o + 2 * AA[a]:o + 2 * AA[a] + 2] != b'\xff\xff': return False
        known += m[o:o + 40] != b'\xff' * 40
    return known > 0
CODE = dict(zip((a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'), 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
NEAR = {a: {CODE[c[:i] + n + c[i + 1:]] for c in CODE if CODE[c] == a for i in range(3) for n in 'TCAG'} for a in AA}
DROP = {a: [i * 2 for x, i in AA.items() if x not in NEAR[a]] for a in AA}
def reduce(b, s):
    b = bytearray(b)
    for i, a in enumerate(s):
        for o in DROP.get(a, ()): b[3 + i * 40 + o:5 + i * 40 + o] = b'\xff\xff'
    return bytes(b)
START = re.compile(rb'(?:\n|\A)(\d+)\t(267|268)\t\x1f\x8b')
def work(rng):
    by_len, res = proteins(), []; n = 0
    with open(F, 'rb') as f:
        mm = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ); p = rng[0]; m = START.search(mm, p)
        while m and m.start() < rng[1]:
            n += 1; e = m.end() - 2; nx = re.compile(rb'\n(\d+)\t(\d+)\t\x1f\x8b').search(mm, e); stop = nx.start() if nx else len(mm)
            try: b = zlib.decompress(ESC.sub(lambda x: E.get(x[1], x[1]), mm[e:stop]), 31)
            except zlib.error: b = b''
            if b[:3] == b'VEP':
                for q, s in by_len.get((len(b) - 3) // 40, ()):
                    if matches(b, s): res.append((q, 'sift' if m[2] == b'267' else 'polyphen', reduce(b, s)))
            m = START.search(mm, stop) if nx else None
    return n, res
if __name__ == '__main__':
    size, k = os.path.getsize(F), 6; w = size // k + 1
    if os.path.exists(out): os.remove(out)
    db = sqlite3.connect(out); db.execute('create table matrix(id integer primary key, data blob)'); db.execute('create table prediction(protein text, tool text, matrix int, primary key(protein, tool)) without rowid')
    n, ids = 0, {}
    with Pool(k) as pool:
        for c, res in pool.imap_unordered(work, [(i * w, min(size, (i + 1) * w)) for i in range(k)]):
            n += c
            for q, t, b in res:
                if b not in ids: ids[b] = len(ids) + 1; db.execute('insert into matrix values(?,?)', (ids[b], b))
                db.execute('insert or ignore into prediction values(?,?,?)', (q, t, ids[b]))
    db.commit(); db.execute('vacuum'); tot = sum(len(v) for v in proteins().values())
    print(n, 'matrices read,', len(ids), 'kept;', dict(db.execute('select tool, count(*) from prediction group by 1')), 'of', tot, 'proteins;', os.path.getsize(out) / 1e6, 'MB')
