# Mock of the genomic services for Genome Nexus

Genome Nexus takes a large part of its answers from five external services. The results of a run would depend on them: one is offline, others limit the requests, and their data change over time. In RESTgym, this mock answers in their place, in the container of the API, without internet access.

The mock is designed to be as close as possible to the real services, also in the scientific content: most of its answers are computed with the same software and the same public data.

## How it is plugged in

`entrypoint.sh` starts `genomics_mock.py` on port 8090, and sets the URLs of the services in the options of the API. The mock logs every request, with the beginning of the answer, in `logs/genomics-mock.log` of the results of the run.

| Service | Used for | Path in the mock |
|---|---|---|
| Ensembl, Variant Effect Predictor (VEP) | All the annotations | `/vep/human/hgvs/`, `/vep/human/id/` |
| Ensembl, sequences | `nucleotide_context` | `/sequence/region/human/` |
| Ensembl, cross-references | `GET /ensembl/xrefs` | `/xrefs/id/` |
| MyVariant.info | `my_variant_info` | `/myvariant/` |
| Mutation Assessor | `mutation_assessor` | `/mutation-assessor` |
| OncoKB | `oncokb` | `/oncokb` |
| RCSB PDB | `/pdb/header` | `/pdb/` |

## How it answers

- **Ensembl VEP: computed.** `vep-worker.pl` runs the real VEP (release 116), with the real genome (GRCh37) and genes of Ensembl. Any variant gets its real consequences on every transcript, also if no one has ever observed it. The identifiers, the protein domains and the known variants come from the database of Ensembl, ClinVar and dbSNP.
- **SIFT and PolyPhen: real scores**, from the predictions of Ensembl. They are included only for the proteins of 1,482 genes related to cancer (those of OncoKB and of the mutation hotspots), and for the changes of one nucleotide.
- **Sequences: real**, from the genome.
- **Cross-references: real**, from the database of Ensembl.
- **MyVariant.info: real data**, rebuilt from ClinVar and dbSNP. A variant not in them gets 404, as in the real service.
- **RCSB PDB: real data**, rebuilt from the index files of the Protein Data Bank, for all its 264,761 entries: title, molecules, chains, organism, method and authors.
- **OncoKB: always 401**, with the body of the real service, since Genome Nexus has no token for it.
- **Mutation Assessor: estimated.** The real service is offline, and its scores are not available. The functional impact is estimated from SIFT and PolyPhen, with the thresholds of Mutation Assessor (0.8, 1.935 and 3.5). **These scores are plausible, but they are not real and must not be used in science.**

The errors have the status codes and texts of the real services.

## Comparison with the real services

In December 2026, the mock and the real Ensembl VEP were compared on 133 variants, chosen by hand or at random. For all the 912 pairs of variant and transcript in both answers, these were equal: consequences, impact, gene, biotype, exon, intron, codons, amino acids, and positions in the transcript and in the protein. The 14 error messages were equal too.

A sample of 685 requests of 2024, when Genome Nexus still used the real services, was also sent again. The answers were the same, except for the differences below and for the errors that the API used to hide.

## Known differences

- **Known variants:** the mock knows 1.2 million variants of ClinVar (all those of the genes related to cancer, and the pathogenic ones of the others), and 480,000 of dbSNP (common in the population and in the coding regions, or cited in publications). For the other dbSNP ids, it answers that the variant does not exist.
- **Regulatory regions** are not computed: a variant in a regulatory region outside the genes is `intergenic_variant`.
- **COSMIC, HGMD and gnomAD** are not included, for their license or size.
- **Equivalent positions:** an insertion in a repeated sequence can be described at another position with the same effect.
- **ClinVar:** all the records (RCV) of a variant have the clinical significance of the variant.
- **PDB:** the details of the experiment (e.g., the expression system) are missing.
- **Rate limits** are not simulated.

## Files

| File | Content |
|---|---|
| `genomics_mock.py` | The server |
| `vep-worker.pl` | Runs VEP. The mock keeps two of these processes loaded, so an answer takes a few milliseconds |
| `data/` | The data, in compressed SQLite databases. The image decompresses them (about 1.2 GB) |
| `build/` | The scripts that created the data, and the list of the genes related to cancer |

The genome, the genes and VEP are downloaded when the image is built, at fixed versions (see the `Dockerfile`).

## Sources of the data

| Data | Source |
|---|---|
| Genome, genes, proteins, cross-references, SIFT and PolyPhen | Ensembl, release 116 for GRCh37 (https://grch37.ensembl.org) |
| VEP | https://github.com/Ensembl/ensembl-vep, release 116 (Apache-2.0) |
| Clinical variants | ClinVar, December 2026 (https://www.ncbi.nlm.nih.gov/clinvar/) |
| Known variants and frequencies | dbSNP, build 151 (https://www.ncbi.nlm.nih.gov/snp/), and Ensembl for the variants reviewed by experts |
| Protein structures | Protein Data Bank, December 2026 (https://www.rcsb.org) |
