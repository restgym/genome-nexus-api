"""ensembl-alleles.tsv: position and all the alleles of the best-known variants, as Ensembl gives them (it takes them from dbSNP)."""
import json, os, sys, time, urllib.request
ids, out = open(sys.argv[1]).read().split(), sys.argv[2]
done = {l.split('\t')[0] for l in open(out)} if os.path.exists(out) else set()
ids = [f'rs{i}' for i in ids if f'rs{i}' not in done]
with open(out, 'a') as f:
    for n in range(0, len(ids), 200):
        for attempt in range(5):
            try:
                r = urllib.request.Request('https://grch37.rest.ensembl.org/variation/homo_sapiens', json.dumps({'ids': ids[n:n + 200]}).encode(), {'Content-Type': 'application/json', 'Accept': 'application/json'})
                answer = json.load(urllib.request.urlopen(r, timeout=120)); break
            except Exception as e: print(n, e, flush=True); time.sleep(5 * (attempt + 1))
        else: continue
        for k, v in answer.items():
            for m in v['mappings']:
                if len(m['seq_region_name']) <= 2: f.write('\t'.join(map(str, (k, m['seq_region_name'], m['start'], m['end'], m['allele_string'], m['strand']))) + '\n')
        f.flush(); time.sleep(.2)
        if n % 10000 == 0: print(n, 'of', len(ids), time.strftime('%T'), flush=True)
