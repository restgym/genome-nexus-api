# Genome Nexus

# The reference genome (GRCh37) and its genes, from Ensembl: the mock of the external services computes its answers from them
# (see mocks/genomics/README.md). They are about 900 MB, so they are downloaded here instead of being in the repository
FROM restgym/api-base:java8 AS genome
RUN apt-get update && apt-get install -y --no-install-recommends curl samtools tabix && rm -rf /var/lib/apt/lists/*
RUN mkdir /genome && cd /genome \
    && curl -fsSL --retry 5 -O https://ftp.ensembl.org/pub/grch37/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz \
    && echo "0a43b56dec40debae976d6e70cac68ea6ed874f9fb7c8c814363702ff1d47865  Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz" | sha256sum -c \
    && gunzip -c Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz | bgzip -@ 4 > genome.fa.gz \
    && samtools faidx genome.fa.gz \
    && rm Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz
RUN cd /genome \
    && curl -fsSL --retry 5 -O https://ftp.ensembl.org/pub/grch37/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz \
    && echo "56bc520f5e9cbc14ab4d03b472355b572818729fa422b905ba62d58291590058  Homo_sapiens.GRCh37.87.gtf.gz" | sha256sum -c \
    && gunzip -c Homo_sapiens.GRCh37.87.gtf.gz | grep -v '^#' | LC_ALL=C sort -t "$(printf '\t')" -k1,1 -k4,4n -k5,5n | bgzip > genes.gtf.gz \
    && tabix -p gff genes.gtf.gz \
    && rm Homo_sapiens.GRCh37.87.gtf.gz
# The Variant Effect Predictor of Ensembl (release 116), the software of the real service: only its code, without tests and data
RUN mkdir /vep && cd /vep \
    && while read -r repository commit; do \
        mkdir "$repository" \
        && curl -fsSL --retry 5 "https://codeload.github.com/Ensembl/$repository/tar.gz/$commit" | tar -xz -C "$repository" --strip-components=1 --wildcards '*/modules' \
        || exit 1; \
    done <<COMMITS
ensembl-vep cd022438c24e146d1c9458ee545a09730c04652a
ensembl 0d852313c420a1d5128b6774635125ebbac03350
ensembl-variation ba82991cb42253330e1cded8e42eccbf26ac439c
ensembl-funcgen 90049ea7ee4d8ae3a6d298dca46d6c6ab20538c4
ensembl-io 6afb5dc27a5ae6881d75959153fbe6e9a4a7e788
COMMITS

# Base image: Ubuntu 22.04, Java 8 (headless JRE), mitmproxy and the RESTgym infrastructure (see infrastructure/api/Dockerfile)
FROM restgym/api-base:java8

# MongoDB 6.0, from the repository of MongoDB. Every package is pinned to its version, since the repository serves all of
# them and mongodb-org would install the latest otherwise
RUN apt-get update \
    && apt-get install -y --no-install-recommends curl gnupg xz-utils \
    && curl -fsSL https://www.mongodb.org/static/pgp/server-6.0.asc | gpg --dearmor -o /usr/share/keyrings/mongodb-server-6.0.gpg \
    && echo "deb [ arch=amd64,arm64 signed-by=/usr/share/keyrings/mongodb-server-6.0.gpg ] https://repo.mongodb.org/apt/ubuntu jammy/mongodb-org/6.0 multiverse" > /etc/apt/sources.list.d/mongodb-org-6.0.list \
    && apt-get update \
    && apt-get install -y --no-install-recommends mongodb-org-server=6.0.29 mongodb-database-tools=100.19.1 \
    && rm -rf /var/lib/apt/lists/*

# The libraries of VEP
RUN apt-get update \
    && apt-get install -y --no-install-recommends perl libbio-perl-perl libbio-db-hts-perl libdbi-perl libdbd-sqlite3-perl libjson-perl \
        libset-intervaltree-perl libtry-tiny-perl liblist-moreutils-perl libio-string-perl liburi-perl libwww-perl tabix \
    && rm -rf /var/lib/apt/lists/*
COPY --from=genome /vep /vep
COPY --from=genome /genome /genome

# The database of the API (see database/README.md), restored here because it takes about 30 seconds
COPY ./apis/genome-nexus/database/ /tmp/database/
RUN mkdir -p /data/db \
    && mongod --fork --logpath /tmp/mongodb.log --dbpath /data/db \
    && xz -dc /tmp/database/annotator.archive.xz | mongorestore --quiet --archive \
    && mongod --shutdown --dbpath /data/db \
    && rm -rf /tmp/database /tmp/mongodb.log

# The databases of the mock
COPY ./apis/genome-nexus/mocks/genomics/data/ /mock-data/
RUN xz -d -T0 /mock-data/*.xz

# The API: its executable, its specifications and scripts
COPY ./apis/genome-nexus/ /api/
RUN rm -rf /api/database /api/mocks/genomics/data /api/mocks/genomics/build

# The classes of the API, extracted from its executable to compute the code coverage
RUN python3 /infrastructure/api/extract-classes.py org.cbioportal.genome_nexus

# Startup script (in /api): starts the API, the collection of code coverage and the proxy (see infrastructure/api/restgym-api.sh)
ENTRYPOINT ["bash", "/api/entrypoint.sh"]
