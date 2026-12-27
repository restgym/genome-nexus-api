#!/usr/bin/env python3
"""Mock of the services that Genome Nexus calls: Ensembl REST (VEP, sequences, cross-references), MyVariant.info, Mutation Assessor,
OncoKB and RCSB PDB. See README.md.

    python3 genomics_mock.py --port 8090 --data DIR --vep-worker COMMAND [ARGUMENT ...]
"""
import argparse, datetime, http.server, json, queue, re, sqlite3, subprocess, sys, textwrap, threading, urllib.parse

COMPLEMENT = str.maketrans('ACGT', 'TGCA')
AMINO_ACIDS = {a: i for i, a in enumerate('ACDEFGHIKLMNPQRSTVWY')}
PREDICTIONS = {'sift': ('tolerated', 'deleterious', 'tolerated_low_confidence', 'deleterious_low_confidence'),
               'polyphen': ('probably_damaging', 'possibly_damaging', 'benign', 'unknown')}
REFSEQ_CHROMOSOMES = dict(zip([str(n) for n in range(1, 23)] + ['X', 'Y'], (10, 11, 11, 11, 9, 11, 13, 10, 11, 10, 9, 11, 10, 8, 9, 9, 10, 9, 9, 10, 8, 10, 10, 9)))


class ServiceError(Exception):
    def __init__(self, status, body, content_type='application/json'):
        self.status, self.body, self.content_type = status, body, content_type


def ensembl_error(message):
    return ServiceError(400, {'error': message})


class Databases(threading.local):
    """The databases of data/ (see build/), open in each thread."""
    folder = None

    def __getattr__(self, name):
        connection = sqlite3.connect(f'file:{Databases.folder}/{name}.sqlite?mode=ro&immutable=1', uri=True)
        connection.row_factory = sqlite3.Row
        setattr(self, name, connection)
        return connection


db = Databases()


# --- Ensembl VEP ---------------------------------------------------------------------------------------------------------------

class Vep:
    """The processes that keep VEP loaded (vep-worker.pl)."""

    def __init__(self, command, number):
        self.command, self.free = command, queue.Queue()
        for _ in range(number):
            self.free.put(self.start())

    def start(self):
        return subprocess.Popen(self.command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, encoding='utf-8')

    def ask(self, request):
        process = self.free.get()
        try:
            process.stdin.write(json.dumps(request) + '\n')
            process.stdin.flush()
            answer = process.stdout.readline()
            if not answer:
                raise OSError('VEP stopped')
        except OSError:
            process.kill()
            process = self.start()
            raise ServiceError(500, {'error': 'Internal Server Error'})
        finally:
            self.free.put(process)
        answer = json.loads(answer)
        if 'error' in answer:
            # like Ensembl, which answers with the message of the exception of VEP
            print('VEP:', answer['error'], file=sys.stderr, flush=True)
            message = re.search(r'^MSG: (.*)$', answer['error'], re.M)
            raise ensembl_error(message.group(1) if message else answer['error'].split('\n')[0])
        return answer


def on_forward_strand(alleles, strand):
    return [a.translate(COMPLEMENT)[::-1] for a in alleles] if strand == -1 else alleles


def terms(significance):
    """The clinical significance of ClinVar with the terms of Ensembl."""
    return [t.strip().lower().replace(' ', '_') for t in re.split(r'[/;|,]', significance) if t.strip() not in ('', '-')]


def colocated_variants(result):
    """The known variants with the position and an allele of the result."""
    reference, *alternatives = on_forward_strand(result['allele_string'].split('/'), result['strand'])
    chromosome, start, end = result['seq_region_name'], result['start'], result['end']
    found = {}
    for v in db.variants.execute('select * from variant where chrom = ? and start = ? and end = ? and rs is not null', (chromosome, start, end)):
        if v['ref'] == reference:
            found.setdefault(v['rs'], []).append(v)
    known = {}
    for s in db.variants.execute('select * from snp where chrom = ? and start = ? and end = ?', (chromosome, start, end)):
        known[s['rs']] = s
    answers = []
    for rs in sorted(found.keys() | known.keys()):
        variants, snp = found.get(rs, []), known.get(rs)
        alleles = snp['alleles'].split('/') if snp else [reference]
        alleles += sorted({v['alt'] for v in variants} - set(alleles))
        if alleles[0] != reference or not set(alternatives) & set(alleles[1:]):
            continue
        answer = {'id': f'rs{rs}', 'seq_region_name': chromosome, 'start': start, 'end': end, 'strand': 1, 'allele_string': '/'.join(alleles)}
        significances = [(v['alt'], t) for v in variants for t in terms(v['significance'])]
        if significances:
            answer.update(phenotype_or_disease=1, clin_sig=sorted({t for _, t in significances}), clin_sig_allele=';'.join(f'{a}:{t}' for a, t in significances))
        if snp and snp['frequencies']:
            frequencies = dict(zip(snp['alleles'].split('/'), snp['frequencies'].split(',')))
            frequencies = {a: {'af': float(f)} for a, f in frequencies.items() if a in alternatives and f != '.'}
            if frequencies:
                answer['frequencies'] = frequencies
        answers.append(answer)
    return answers


def predictions(protein, position, amino_acid):
    """SIFT and PolyPhen for an amino acid in a position of a protein: each matrix has two bytes for each of them."""
    answer = {}
    for row in db.predictions.execute('select tool, data from prediction join matrix on id = matrix where protein = ?', (protein,)):
        offset = 3 + ((position - 1) * len(AMINO_ACIDS) + AMINO_ACIDS[amino_acid]) * 2
        value = int.from_bytes(row['data'][offset:offset + 2], 'little')
        if len(row['data']) >= offset + 2 and value != 0xFFFF:
            score = (value & 1023) / 1000
            answer[row['tool'] + '_prediction'] = PREDICTIONS[row['tool']][value >> 14]
            answer[row['tool'] + '_score'] = int(score) if score == int(score) else score
    return answer


def complete(result):
    """Adds to a result of VEP what the real service takes from the databases of Ensembl."""
    for c in result.get('transcript_consequences', []):
        c.pop('source', None)
        t = db.ensembl.execute('select t.*, g.symbol, g.symbol_source, g.hgnc_id, g.canonical from transcript t join gene g on g.id = t.gene where t.id = ?', (c['transcript_id'],)).fetchone()
        if not t:
            continue
        if t['symbol']:
            c['gene_symbol'], c['gene_symbol_source'] = t['symbol'], t['symbol_source']
        if t['hgnc_id']:
            c['hgnc_id'] = int(t['hgnc_id']) if t['hgnc_id'].isdigit() else t['hgnc_id']
        if t['canonical'] == t['id']:
            c['canonical'] = 1
        if t['flags']:
            c['flags'] = sorted(t['flags'].split(','), reverse=True)    # the start before the end, as the real service
        if t['ccds']:
            c['ccds'] = t['ccds']
        if t['refseq']:
            c['refseq_transcript_ids'] = t['refseq'].split(',')
        if t['protein']:
            c['protein_id'] = t['protein']
            if 'hgvsp' in c:
                c['hgvsp'] = re.sub(r'^[^:]+', f"{t['protein']}.{t['protein_version']}", c['hgvsp'])
            start, end = c.get('protein_start'), c.get('protein_end')
            if start or end:
                start, end = sorted((start or end, end or start))
                domains = [{'db': d['db'], 'name': d['name']} for d in db.ensembl.execute('select db, name from domain where protein = ? and start <= ? and end >= ?', (t['protein'], end, start))]
                if domains:
                    c['domains'] = domains
            change = re.fullmatch('([A-Z])/([A-Z])', c.get('amino_acids', ''))
            if change and start == end and change[2] in AMINO_ACIDS and 'missense_variant' in c['consequence_terms']:
                c.update(predictions(t['protein'], start, change[2]))
    colocated = colocated_variants(result)
    if colocated:
        result['colocated_variants'] = colocated
    return result


def annotate(notation, values):
    if not values:
        return []
    answer = vep.ask({'format': notation, 'input': values})
    if not answer['results'] and answer['warnings']:
        raise ensembl_error('\n'.join(answer['warnings']))
    return [complete(r) for r in answer['results']]


def annotate_hgvs(values):
    return annotate('hgvs', [str(v) for v in values])


def known_positions(identifier):
    """The positions and alleles of a dbSNP identifier."""
    number = re.fullmatch(r'rs(\d{1,12})', identifier)
    if not number:
        return []
    snp = db.variants.execute('select * from snp where rs = ?', (int(number[1]),)).fetchone()
    if snp:
        return [(snp['chrom'], snp['start'], snp['end'], snp['alleles'])]
    positions = {}
    for v in db.variants.execute('select * from variant where rs = ? order by variation_id', (int(number[1]),)):
        alleles = positions.setdefault((v['chrom'], v['start'], v['end']), [v['ref']])
        if v['ref'] == alleles[0] and v['alt'] not in alleles:
            alleles.append(v['alt'])
    return [(*position, '/'.join([alleles[0]] + sorted(alleles[1:]))) for position, alleles in positions.items()]


def annotate_ids(values):
    lines, unknown = [], []
    for value in map(str, values):
        positions = known_positions(value.strip())
        lines += [f'{chromosome} {start} {end} {alleles} + {value.strip()}' for chromosome, start, end, alleles in positions]
        if not positions:
            unknown.append(value)
    if values and not lines:
        raise ensembl_error('\n'.join(f"No variant found with ID '{v}'" for v in unknown))
    results = annotate('ensembl', lines)
    for result in results:
        result['input'] = result['id']
    return results


# --- Ensembl: sequences and cross-references -----------------------------------------------------------------------------------

def sequence(region):
    parts = re.fullmatch(r'([\w.-]+):(-?\d+)(?:\.\.|-|_)(-?\d+)(?::(-?1))?', region)
    if not parts:
        raise ensembl_error(f'Location {region} not understood')
    name, start, end, strand = re.sub('^chr', '', parts[1], flags=re.I), int(parts[2]), int(parts[3]), int(parts[4] or 1)
    if start > end:
        raise ensembl_error(f'Cannot request a slice whose start is greater than its end. Start: {start}. End: {end}')
    if end - start >= 10_000_000:
        raise ensembl_error(f'{end - start + 1} is greater than the maximum allowed length of 10000000. Request smaller regions of sequence')
    length = vep.ask({'sequence': [name, 1, 1, 1]})['length']
    start, end = max(start, 1), min(end, length)
    if length <= 0 or start > end:
        raise ensembl_error(f'No slice found for location {region}')
    return {'query': region, 'id': f'chromosome:GRCh37:{name}:{start}:{end}:{strand}', 'seq': vep.ask({'sequence': [name, start, end, strand]})['sequence'], 'molecule': 'dna'}


def cross_references(accession):
    identifier = accession.strip().upper().split('.')[0]
    if not any(db.ensembl.execute(f'select 1 from {table} where {column} = ?', (identifier,)).fetchone()
               for table, column in (('gene', 'id'), ('transcript', 'id'), ('domain', 'protein'), ('object_xref', 'object'))):
        raise ensembl_error(f"ID '{accession}' not found")
    answers = []
    for r in db.ensembl.execute('select x.*, o.extra, d.name, d.display_name from object_xref o join xref x on x.id = o.xref join db d on d.id = x.dbname where o.object = ?', (identifier,)):
        answer = {'dbname': r['name'], 'db_display_name': r['display_name'], 'primary_id': r['primary_id'], 'display_id': r['display_id'], 'version': r['version'] or '0',
                  'description': r['description'], 'info_type': r['info_type'], 'info_text': r['info_text'] or '', 'synonyms': (r['synonyms'] or '').split('\t') if r['synonyms'] else []}
        if r['extra']:
            fields = ('xref_identity', 'ensembl_identity', 'xref_start', 'xref_end', 'ensembl_start', 'ensembl_end', 'cigar_line', 'score', 'evalue')
            for field, value in zip(fields, r['extra'].split('\t')):
                answer[field] = None if value == '' else value if field in ('cigar_line', 'evalue') else int(float(value))
        answers.append(answer)
    return answers


# --- MyVariant.info ------------------------------------------------------------------------------------------------------------

def myvariant(identifier):
    """The document of a variant, with what ClinVar and dbSNP know of it. None if they do not know it."""
    p = re.fullmatch(r'chr(\w+):g\.(\d+)(?:_(\d+))?(?:([ACGT])>([ACGT])|(delins|del|ins|dup)([ACGT]*))', identifier)
    if not p:
        return None
    chromosome, start, end, kind = p[1], int(p[2]), int(p[3] or p[2]), p[6]
    if kind == 'ins':
        start, end = end, start
    if kind == 'dup':
        start, end, inserted = start, start - 1, vep.ask({'sequence': [chromosome, start, end, 1]})['sequence']
    alternative = {None: p[5], 'del': '-', 'dup': None}.get(kind, p[7])
    if kind == 'dup':
        alternative = inserted
    v = next((v for v in db.variants.execute('select * from variant where chrom = ? and start = ? and end = ? and alt = ?', (chromosome, start, end, alternative)) if not p[4] or v['ref'] == p[4]), None)
    s = next((s for s in db.variants.execute('select * from snp where chrom = ? and start = ? and end = ?', (chromosome, start, end)) if alternative in s['alleles'].split('/')[1:] and (not p[4] or s['alleles'][0] == p[4])), None)
    if not v and not s:
        return None
    reference, rs = v['ref'] if v else s['alleles'].split('/')[0], v['rs'] if v and v['rs'] else s and s['rs']
    ref, alt = reference.replace('-', ''), alternative.replace('-', '')
    position = {'start': min(start, end), 'end': max(start, end)}
    if ref and alt:
        vcf = {'ref': ref, 'alt': alt, 'position': str(start)}
    else:   # in VCF, insertions and deletions have the base before them
        before = vep.ask({'sequence': [chromosome, start - 1, start - 1, 1]})['sequence']
        vcf = {'ref': before + ref, 'alt': before + alt, 'position': str(start - 1)}
    document = {'_id': identifier, '_version': 1, 'chrom': chromosome, 'hg19': position, 'observed': True, 'vcf': vcf}
    if v:
        accession = f"NC_{'0' * 4}{ {'X': 23, 'Y': 24}.get(chromosome) or int(chromosome):02d}.{REFSEQ_CHROMOSOMES[chromosome]}" if chromosome in REFSEQ_CHROMOSOMES else 'NC_012920.1'
        band = v['start38'] and db.ensembl.execute('select name from band where chrom = ? and start <= ? and end >= ?', (chromosome, start, start)).fetchone()
        conditions = v['conditions'].split('|')
        clinvar = {'_license': 'http://bit.ly/2SQdcI0', 'allele_id': v['allele_id'], 'alt': vcf['alt'], 'chrom': chromosome, 'gene': {'id': str(v['gene_id'] or ''), 'symbol': v['gene']}, 'hg19': position,
                   'hgvs': {'genomic': [accession + identifier[identifier.index(':'):]]}, 'ref': vcf['ref'], 'variant_id': v['variation_id'],
                   'rcv': [{'accession': a, 'clinical_significance': v['significance'], 'conditions': {'name': conditions[min(i, len(conditions) - 1)]}, 'origin': v['origin'].replace(';', ', '),
                            'preferred_name': v['name'], 'review_status': v['review']} for i, a in enumerate(v['rcv'].split('|'))]}
        coding = re.match(r'(N[MR]_[\d.]+)(?:\([^)]*\))?(:\S+)', v['name'])
        clinvar['hgvs']['coding'] = [coding[1] + coding[2]] if coding else []
        if band:
            clinvar['cytogenic'] = chromosome + band['name']
        if v['start38']:
            clinvar['hg38'] = {'start': int(v['start38']), 'end': int(v['end38'])}
        if v['rs']:
            clinvar['rsid'] = f"rs{v['rs']}"
        document['clinvar'] = clinvar
    if rs:
        frequencies = {a: {} for a in ((s['alleles'].split('/')) if s else (reference, alternative))}
        if s and s['frequencies']:
            for a, f in zip(s['alleles'].split('/'), s['frequencies'].split(',')):
                if f != '.':
                    frequencies[a]['1000g'] = float(f)
        if v and v['af_exac'] is not None:
            frequencies.setdefault(alternative, {})['exac'] = v['af_exac']
            frequencies[reference]['exac'] = round(1 - v['af_exac'], 5)
        kinds = {None: 'snv', 'del': 'del', 'ins': 'ins', 'dup': 'ins', 'delins': 'delins'}
        document['dbsnp'] = {'_license': 'http://bit.ly/2AqoLOc', 'alleles': [{'allele': a, 'freq': f} for a, f in frequencies.items()], 'alt': vcf['alt'], 'chrom': chromosome, 'dbsnp_build': 151,
                             'hg19': position, 'ref': vcf['ref'], 'rsid': f'rs{rs}', 'vartype': kinds[kind]}
    return document


def myvariant_bulk(identifiers):
    answers = []
    for identifier in identifiers:
        document = myvariant(identifier)
        answers.append({'query': identifier, **document} if document else {'query': identifier, 'notfound': True})
    return answers


# --- Mutation Assessor ---------------------------------------------------------------------------------------------------------

def mutation_assessor(variant):
    """The real service is offline, and its scores are not available. The score is estimated from SIFT and PolyPhen."""
    p = re.fullmatch(r'(?:hg19,)?(\w+),(\d+),([ACGT]),([ACGT])', variant)
    answer = {'input': variant, 'info': 'invalid variant'}
    if not p:
        return [answer]
    answer['info'] = 'not mapped to a protein'
    results = vep.ask({'format': 'ensembl', 'input': [f'{p[1]} {p[2]} {p[2]} {p[3]}/{p[4]} + .']})['results']
    consequences = complete(results[0]).get('transcript_consequences', []) if results else []
    missense = [c for c in consequences if 'missense_variant' in c['consequence_terms']]
    c = next((c for c in missense if c.get('canonical')), missense[0] if missense else None)
    if not c:
        return [answer]
    before, after = c['amino_acids'].split('/')
    uniprot = db.ensembl.execute('select uniprot from transcript where id = ?', (c['transcript_id'],)).fetchone()['uniprot'] or ''
    answer.update({'info': '', 'chr': p[1], 'gene': c.get('gene_symbol', ''), 'rgaa': before, 'rgvt': f'{p[3]}/{p[4]}', 'var': f"{before}{c['protein_start']}{after}", 'uprot': uniprot,
                   'rsprot': '', 'up_pos': c['protein_start'], 'up_res': before, 'rs_pos': c['protein_start'], 'rs_res': before})
    if 'sift_score' in c or 'polyphen_score' in c:
        damage = [1 - c['sift_score']] if 'sift_score' in c else []
        damage += [c['polyphen_score']] if 'polyphen_score' in c else []
        score = round(5 * sum(damage) / len(damage) - 1, 3)
        # the thresholds of Mutation Assessor
        answer.update(F_score=score, F_impact='neutral' if score <= 0.8 else 'low' if score <= 1.935 else 'medium' if score <= 3.5 else 'high')
    return [answer]


# --- RCSB PDB ------------------------------------------------------------------------------------------------------------------

def pdb_header(identifier):
    """The header of an entry of the Protein Data Bank, in the PDB format: lines of 80 characters."""
    entry = db.pdb.execute('select * from pdb where id = ?', (identifier.upper(),)).fetchone()
    if not entry:
        raise ServiceError(404, '<!DOCTYPE html>\n<html>\n<head>\n    <meta charset="UTF-8">\n    <title>404 Not Found</title>\n</head>\n<body>\n<h1>404 Not Found</h1>\n</body>\n</html>\n', 'text/html')
    month, day, year = entry['date'].split('/')
    date = f"{day}-{'JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC'.split()[int(month) - 1]}-{year}"
    lines = [f"HEADER    {entry['class'].upper()[:40]:<40}{date}   {entry['id']}"]

    def record(name, items):
        number = 0
        for item in items:
            for part in textwrap.wrap(item, 68, break_on_hyphens=False) or ['']:
                number += 1
                lines.append(f'{name:<10}{part}' if number == 1 else f'{name:<6} {number:>3} {part}')

    molecules = [m.split('=', 1) for m in entry['molecules'].split('\t') if '=' in m]
    organisms = [o.strip().upper() for o in entry['source'].split(';') if o.strip()]
    record('TITLE', [entry['title'].upper()])
    compound, source = [], []
    for i, (chains, name) in enumerate(molecules, 1):
        compound += [f'MOL_ID: {i};', f'MOLECULE: {name};', f"CHAIN: {chains.replace(',', ', ')};"]
    if organisms:
        for i in range(1, len(molecules) + 1 if len(organisms) in (1, len(molecules)) else 2):
            source += [f'MOL_ID: {i};', f'ORGANISM_SCIENTIFIC: {organisms[i - 1] if len(organisms) > 1 else organisms[0]};']
    for name, items in (('COMPND', compound), ('SOURCE', source)):
        record(name, items)    # Genome Nexus ignores a last field without the semicolon
    record('EXPDTA', [entry['method'].upper()])
    record('AUTHOR', [','.join('.'.join(reversed(a.rsplit(', ', 1))).replace('..', '.').upper() for a in re.split(r'(?<=\.), ', entry['authors']))])
    return '\n'.join(f'{line:<80}' for line in lines + ['END']) + '\n'


# --- Server --------------------------------------------------------------------------------------------------------------------

ONCOKB_ERROR = {'title': 'Unauthorized', 'status': 401, 'detail': 'Full authentication is required to access this resource', 'path': '/api/v1/annotate/mutations/byProteinChange', 'message': 'error.http.401'}


class Handler(http.server.BaseHTTPRequestHandler):
    protocol_version = 'HTTP/1.1'

    def answer(self, body):
        path, _, query = self.path.partition('?')
        service, _, value = path.lstrip('/').partition('/')
        value, parameters = urllib.parse.unquote(value), urllib.parse.parse_qs(query, keep_blank_values=True)
        post = self.command == 'POST'
        if service == 'vep':
            kind, _, value = value.removeprefix('human/').partition('/')
            annotate_all, key = {'hgvs': (annotate_hgvs, 'hgvs_notations'), 'id': (annotate_ids, 'ids')}[kind]
            if not post:
                return annotate_all([value])
            try:
                values = json.loads(body)[key]
            except (ValueError, KeyError, TypeError):
                raise ensembl_error(f' Cannot find "{key}" key in your POST. Please check the format of your message against the documentation')
            if len(values) > 200:
                raise ensembl_error('POST message too large. You have submitted {} elements but a limit of 200 is in place. Request smaller regions or fewer IDs'.format(len(values)))
            try:
                return annotate_all(values)
            except ServiceError as e:
                if e.status == 400:   # the real service answers with an empty list
                    return []
                raise
        if service == 'sequence':
            return sequence(value.removeprefix('region/human/'))
        if service == 'xrefs':
            if '/' in value.removeprefix('id/'):
                raise ServiceError(404, {'error': 'page not found. Please check your uri and refer to our documentation https://grch37.rest.ensembl.org/'})
            return cross_references(value.removeprefix('id/'))
        if service == 'myvariant':
            if post:
                return myvariant_bulk(urllib.parse.parse_qs(body).get('ids', [''])[0].split(','))
            document = myvariant(value)
            if not document:
                raise ServiceError(404, {'code': 404, 'success': False, 'error': 'Not Found.'})
            return document
        if service == 'mutation-assessor':
            return mutation_assessor(parameters.get('var', [''])[0])
        if service == 'oncokb':
            raise ServiceError(401, ONCOKB_ERROR, 'application/problem+json')
        if service == 'pdb':
            return pdb_header(value.removesuffix('.pdb'))
        raise ServiceError(404, {'error': 'page not found'})

    def handle_request(self):
        body = self.rfile.read(int(self.headers.get('Content-Length') or 0)).decode('utf-8', 'replace')
        try:
            status, content, content_type = 200, self.answer(body), 'application/json'
        except ServiceError as e:
            status, content, content_type = e.status, e.body, e.content_type
        except Exception as e:
            print(f'{self.command} {self.path}: {type(e).__name__}: {e}', file=sys.stderr, flush=True)
            status, content, content_type = 500, {'error': 'Internal Server Error'}, 'application/json'
        if isinstance(content, str):
            content_type = 'text/plain' if status == 200 else content_type
        else:
            content = json.dumps(content, separators=(',', ':'))
        data = content.encode()
        self.send_response(status)
        self.send_header('Content-Type', content_type)
        self.send_header('Content-Length', str(len(data)))
        self.end_headers()
        self.wfile.write(data)
        with log_lock:
            print(datetime.datetime.now().isoformat(timespec='milliseconds'), status, self.command, self.path[:500], body[:500].replace('\n', ' '), '->', content[:200].replace('\n', ' '), file=log, flush=True)

    do_GET = do_POST = handle_request

    def log_message(self, *_):
        pass


class Server(http.server.ThreadingHTTPServer):
    daemon_threads = True
    request_queue_size = 256


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--port', type=int, default=8090)
    parser.add_argument('--data', required=True, help='the folder of the databases')
    parser.add_argument('--log', help='the file of the requests received (default: standard output)')
    parser.add_argument('--workers', type=int, default=2, help='the processes of VEP')
    parser.add_argument('--vep-worker', nargs='+', required=True, help='the command that starts vep-worker.pl')
    options = parser.parse_args()
    Databases.folder, log_lock = options.data, threading.Lock()
    log = open(options.log, 'a', encoding='utf-8') if options.log else sys.stdout
    vep = Vep(options.vep_worker, options.workers)
    vep.ask({'sequence': ['1', 1, 1, 1]})
    Server(('127.0.0.1', options.port), Handler).serve_forever()
