# Database of Genome Nexus

`annotator.archive.xz` is the MongoDB database of Genome Nexus for the human genome GRCh37, compressed. It is restored when the image is built.

It comes from the official image of the database, `genomenexus/gn-mongo` (4 August 2023, digest `sha256:fff2ec482c0c03d8e19023f0dd8dcb408d376a53d06bddbcbfbb5563160de9a0`). It was exported with `mongodump --archive`, without changes. The original database runs on MongoDB 4.0, no longer supported: RESTgym uses MongoDB 6.0.

| Collection | Content | Documents |
|---|---|---|
| `clinvar.mutation` | Variants of ClinVar | 2,247,188 |
| `ptm.experimental` | Post-translational modifications of the proteins | 908,916 |
| `ensembl.biomart_transcripts` | Transcripts of Ensembl | 215,170 |
| `signal.mutation` | Mutations of SIGNAL | 114,351 |
| `ensembl.canonical_transcript_per_hgnc` | Canonical transcript of each gene | 43,626 |
| `pfam.domain` | Protein domains of PFAM | 16,712 |
| `hotspot.mutation` | Mutation hotspots in cancer | 4,449 |
| `oncokb.gene` | Genes of OncoKB | 1,068 |
| `version` | Versions of the sources | 7 |
