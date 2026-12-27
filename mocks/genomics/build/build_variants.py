"""variants.sqlite: the known variants, from ClinVar (variant_summary.txt and clinvar.vcf, GRCh37): all those of the cancer genes, and
the pathogenic ones of the other genes. And, from dbSNP, the common variants in the coding regions or cited in
publications (build 151), and all the alleles of the variants reviewed by experts (through Ensembl)."""
import gzip, os, re, sqlite3, sys
raw, genes_file, out = sys.argv[1:4]; want = set(open(genes_file).read().split())
if os.path.exists(out): os.remove(out)
db = sqlite3.connect(out)
db.execute('''create table variant(chrom text, start int, end int, ref text, alt text, rs int, allele_id int, variation_id int, name text, gene_id int, gene text,
 significance text, review text, rcv text, origin text, conditions text, cytogenetic text, start38 int, end38 int, af_exac real, af_esp real, af_1000g real)''')
af = {}
for l in gzip.open(f'{raw}/clinvar.vcf.gz', 'rt'):
    if l[0] == '#' or 'AF_' not in l: continue
    c = l.split('\t'); i = dict(x.split('=', 1) for x in c[7].rstrip().split(';') if '=' in x); af[i['ALLELEID']] = [i.get(k) for k in ('AF_EXAC', 'AF_ESP', 'AF_TGP')]
p38, rows = {}, {}
for l in gzip.open(f'{raw}/variant_summary.txt.gz', 'rt', errors='replace'):
    c = l.rstrip('\n').split('\t')
    if c[16] == 'GRCh38': p38[c[0]] = (c[19], c[20]); continue
    if c[16] != 'GRCh37' or c[31] in ('-1', '') or not re.fullmatch('[ACGT]{1,50}', c[32]) or not re.fullmatch('[ACGT]{1,50}', c[33]): continue
    if c[4] not in want and not re.match(r'(Likely )?[Pp]athogenic', c[6]): continue
    pos, r, a = int(c[31]), c[32], c[33]
    while r and a and r[-1] == a[-1] and len(r) + len(a) > 2: r, a = r[:-1], a[:-1]
    while r and a and r[0] == a[0]: r, a, pos = r[1:], a[1:], pos + 1
    if r == a: continue
    rows[c[0]] = [c[18], pos, pos + len(r) - 1, r or '-', a or '-', int(c[9]) if c[9] not in ('-1', '-', '') else None, int(c[0]), int(c[30]), c[2], int(c[3]) if c[3].isdigit() else None, c[4], c[6], c[24], c[11], c[14], c[13][:200], c[10]]
for k, r in rows.items(): db.execute(f'insert into variant values({",".join("?" * 22)})', r + list(p38.get(k, (None, None))) + (af.get(k) or [None] * 3))
db.execute('create table snp(rs integer primary key, chrom text, start int, end int, alleles text, frequencies text)')
for l in open(f'{raw}/dbsnp-common.vcf'):
    if not re.search(';(PM|NS[FMN]|SYN);', l): continue
    c = l.rstrip('\n').split('\t'); r, a, pos = c[3], c[4].split(','), int(c[1])
    if any(len(x) != len(r) for x in a): r, a, pos = r[1:], [x[1:] for x in a], pos + 1
    i = dict(x.split('=', 1) for x in c[7].split(';') if '=' in x)
    db.execute('insert or ignore into snp values(?,?,?,?,?,?)', (int(c[2][2:]), c[0], pos, pos + len(r) - 1, '/'.join(x or '-' for x in [r] + a), i.get('CAF')))
for l in open(f'{raw}/ensembl-alleles.tsv'):
    rs, chrom, start, end, alleles, strand = l.rstrip('\n').split('\t')
    if strand == '1' and re.fullmatch('[ACGT/-]+', alleles):
        old = db.execute('select frequencies, alleles from snp where rs = ?', (rs[2:],)).fetchone()
        f = dict(zip(old[1].split('/'), (old[0] or '').split(','))) if old else {}
        db.execute('insert or replace into snp values(?,?,?,?,?,?)', (int(rs[2:]), chrom, int(start), int(end), alleles, ','.join(f.get(a) or '.' for a in alleles.split('/')) if any(f.values()) else None))
db.executescript('create index p on variant(chrom, start); create index r on variant(rs); create index s on snp(chrom, start);'); db.commit(); db.execute('vacuum')
print(db.execute('select count(*) from snp').fetchall(), db.execute('select count(*), count(distinct rs), count(af_exac) from variant').fetchall(), os.path.getsize(out) / 1e6, 'MB')
