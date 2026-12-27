"""ensembl.sqlite: what VEP and the xrefs service answer besides what is computed from the genes: canonical transcripts,
RefSeq, HGNC, UniProt and CCDS ids, versions of the proteins, domains, cross-references. From the MySQL dumps of Ensembl."""
import gzip, os, re, sqlite3, sys, collections
raw, out = sys.argv[1], sys.argv[2]
UN = re.compile(r'\\(.)')
def rows(t):
    with gzip.open(f'{raw}/{t}.txt.gz', 'rt', encoding='utf-8', errors='replace', newline='\n') as f:
        for l in f: yield [None if c == r'\N' else UN.sub(r'\1', c) if '\\' in c else c for c in l.rstrip('\n').split('\t')]
if os.path.exists(out): os.remove(out)
db = sqlite3.connect(out)
db.executescript('''
create table gene(id text primary key, version int, biotype text, symbol text, symbol_source text, hgnc_id text, canonical text, chrom text, start int, end int) without rowid;
create table transcript(id text primary key, version int, gene text, protein text, protein_version int, ccds text, refseq text, uniprot text, flags text) without rowid;
create table domain(protein text, start int, end int, db text, name text);
create table xref(id integer primary key, dbname int, primary_id text, display_id text, version text, description text, info_type text, info_text text, synonyms text);
create table object_xref(object text, xref int, extra text);
create table band(chrom text, start int, end int, name text);
create table db(id integer primary key, name text, display_name text);''')
dbs = {r[0]: r for r in rows('external_db')}
genes, tr, tl = {}, {}, {}
for r in rows('gene'): genes[r[0]] = r
for r in rows('transcript'): tr[r[0]] = r
for r in rows('translation'): tl[r[0]] = r
chrom = {r[0]: r[1] for r in rows('seq_region') if r[2] == '2' or re.fullmatch(r'\d+|[XYM]T?', r[1])}
genes = {k: r for k, r in genes.items() if r[3] in chrom and r[12].startswith('ENSG')}
tr = {k: r for k, r in tr.items() if r[1] in genes}
tl = {k: r for k, r in tl.items() if r[1] in tr}
stable = {('Gene', k): r[12] for k, r in genes.items()} | {('Transcript', k): r[13] for k, r in tr.items()} | {('Translation', k): r[6] for k, r in tl.items()}
by_tr = {r[1]: r for r in tl.values()}
flags = {}
for l in gzip.open(f'{raw}/Homo_sapiens.GRCh37.87.gtf.gz', 'rt'):
    if '\ttranscript\t' in l and '_NF"' in l:
        found = re.findall(r'tag "(cds_(?:start|end)_NF)"', l)
        if found: flags[re.search(r'transcript_id "(\w+)"', l)[1]] = ','.join(found)
# the names that the REST service gives to the databases of the domains; Seg, Ncoils and similar are not domains
NAMES = {'Smart': 'SMART', 'PRINTS': 'Prints', 'Prosite_profiles': 'PROSITE_profiles', 'Prosite_patterns': 'PROSITE_patterns', 'TIGRfam': 'TIGRFAM'}
# GO terms, probes and similar links are left out of the transcripts and proteins, to keep the file small
links, used = collections.defaultdict(list), set()
ident = {r[0]: r for r in rows('identity_xref')}
SKIP = {'GO', 'goslim_goa'}
for r in rows('object_xref'):
    s = stable.get((r[2], r[1]))
    if s: links[s].append((r[3], r[0]))
xr = {r[0]: r for r in rows('xref')}
syn = collections.defaultdict(list)
for x, s in rows('external_synonym'): syn[x].append(s)
def ids(s, name): return [xr[x] for x, _ in links.get(s, ()) if x in xr and dbs[xr[x][1]][1] == name]
for r in genes.values():
    d = xr.get(r[7]); h = ids(r[12], 'HGNC')
    db.execute('insert into gene values(?,?,?,?,?,?,?,?,?,?)', (r[12], r[13], r[1], d and d[3], d and dbs[d[1]][1], h[0][2] if h else None, tr[r[11]][13] if r[11] in tr else None, chrom[r[3]], r[4], r[5]))
for k, r in tr.items():
    t = by_tr.get(k); p = t and t[6]
    acc = [x[2] if '.' in x[2] or not x[4] or x[4] == '0' else x[2] + '.' + x[4] for x in ids(r[13], 'RefSeq_mRNA')]
    ccds = ids(r[13], 'CCDS'); up = p and (ids(p, 'Uniprot/SWISSPROT') or ids(p, 'Uniprot/SPTREMBL'))
    db.execute('insert into transcript values(?,?,?,?,?,?,?,?,?)', (r[13], r[14], genes[r[1]][12], p, t and t[7], ccds[0][3] if ccds else None, ','.join(acc) or None, up[0][2] if up else None, flags.get(r[13])))
an = {r[0]: r for r in rows('analysis')}
pid = {k: r[6] for k, r in tl.items()}
for r in rows('protein_feature'):
    p = pid.get(r[1]); a = an.get(r[7])
    if p and a and a[3] not in (None, 'Seg'): db.execute('insert into domain values(?,?,?,?,?)', (p, r[2], r[3], NAMES.get(a[3], a[3]), r[6]))
n = 0
for s, l in links.items():
    for x, o in l:
        if x not in xr or dbs[xr[x][1]][1] in SKIP: continue
        i = ident.get(o); used.add(x); n += 1
        db.execute('insert into object_xref values(?,?,?)', (s, x, '\t'.join(c or '' for c in i[1:]) if i else None))
for x in used:
    r = xr[x]; db.execute('insert into xref values(?,?,?,?,?,?,?,?,?)', (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], '\t'.join(sorted(syn[x])) or None))
for r in rows('karyotype'):
    if r[1] in chrom: db.execute('insert into band values(?,?,?,?)', (chrom[r[1]], r[2], r[3], r[4]))
for r in dbs.values(): db.execute('insert into db values(?,?,?)', (r[0], r[1], r[5]))
db.executescript('create index d on domain(protein); create index o on object_xref(object); create index g on gene(symbol); create index tg on transcript(gene);')
db.commit(); db.execute('vacuum'); print({t: db.execute(f'select count(*) from {t}').fetchone()[0] for t in ('gene', 'transcript', 'domain', 'xref', 'object_xref')}, os.path.getsize(out) / 1e6, 'MB')
