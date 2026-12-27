"""pdb.sqlite: the headers of the entries of the Protein Data Bank, from its index files (entries.idx, pdb_seqres.txt)."""
import collections, gzip, os, re, sqlite3, sys
raw, out = sys.argv[1], sys.argv[2]
if os.path.exists(out): os.remove(out)
db = sqlite3.connect(out); db.execute('create table pdb(id text primary key, class text, date text, title text, source text, authors text, method text, molecules text) without rowid')
mol = collections.defaultdict(lambda: collections.OrderedDict())
for l in gzip.open(f'{raw}/pdb_seqres.txt.gz', 'rt', errors='replace'):
    if l[0] != '>': continue
    m = re.match(r'>(\w{4})_(\S+) mol:\S+ length:\d+\s*(.*)', l)
    if m: mol[m[1].upper()].setdefault(m[3].strip().upper(), []).append(m[2])
n = 0
for l in open(f'{raw}/entries.idx', errors='replace'):
    c = l.rstrip('\n').split('\t')
    if len(c) < 8 or len(c[0]) != 4: continue
    ms = '\t'.join(','.join(ch) + '=' + name for name, ch in mol[c[0]].items() if name) if c[0] in mol else ''
    db.execute('insert or ignore into pdb values(?,?,?,?,?,?,?,?)', (c[0], c[1], c[2], c[3], c[4], c[5], c[7], ms)); n += 1
db.commit(); db.execute('vacuum'); print(n, 'entries', os.path.getsize(out) / 1e6, 'MB')
