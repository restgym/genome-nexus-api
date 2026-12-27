#!/usr/bin/env bash
# Starts Genome Nexus in RESTgym: see /infrastructure/api/restgym-api.sh

source /infrastructure/api/restgym-api.sh

# The mock of the external services: Ensembl, MyVariant.info, Mutation Assessor, OncoKB and RCSB PDB (see mocks/genomics/README.md)
export PERL5LIB=/vep/ensembl-vep/modules:/vep/ensembl/modules:/vep/ensembl-variation/modules:/vep/ensembl-funcgen/modules:/vep/ensembl-io/modules
restgym_start_service "the mock of the external services" python3 /api/mocks/genomics/genomics_mock.py --port 8090 --data /mock-data \
    --log "$RESTGYM_RESULTS/logs/genomics-mock.log" \
    --vep-worker perl /api/mocks/genomics/vep-worker.pl /genome/genes.gtf.gz /genome/genome.fa.gz /mock-data/ensembl.sqlite

# MongoDB, with the data of the API (restored when the image is built)
mongod --fork --logpath /var/log/mongodb.log --dbpath /data/db --wiredTigerCacheSizeGB 1 || restgym_fail "MongoDB did not start."
restgym_wait_for_port MongoDB 27017
restgym_wait_for_port "the mock of the external services" 8090

# The URLs of the external services are options of the API, which replaces the words in capitals. The parameters are those of its
# application.properties. At startup, the API loads the mutations of SIGNAL into memory, which takes most of the time. To make
# it faster, Java has all its heap from the start (-Xms), and JaCoCo instruments only the classes of the API, the only ones used
# for code coverage
MOCK=http://localhost:8090
restgym_run_api 8080 \
    java -Xms4g -Xmx4g -javaagent:/infrastructure/jacoco/org.jacoco.agent-0.8.12-runtime.jar=includes=org.cbioportal.genome_nexus.*,output=tcpserver,port=12345,address=127.0.0.1 \
        -Dfile.encoding=UTF-8 \
        -Dserver.port=8080 \
        -Dspring.data.mongodb.uri=mongodb://127.0.0.1:27017/annotator \
        "-Dvep.url=$MOCK/vep/human/hgvs/VARIANT?content-type=application/json&xref_refseq=1&ccds=1&canonical=1&domains=1&hgvs=1&numbers=1&protein=1" \
        "-Densembl.sequence.url=$MOCK/sequence/region/human/QUERY?content-type=application/json" \
        "-Dgenexrefs.url=$MOCK/xrefs/id/ACCESSION?content-type=application/json" \
        "-Dmyvariantinfo.url=$MOCK/myvariant/VARIANT" \
        "-DmutationAssessor.url=$MOCK/mutation-assessor?cm=var&var=VARIANT&frm=json" \
        "-Doncokb.url=$MOCK/oncokb?PROTEINCHANGE" \
        "-Dpdb.header_service_url=$MOCK/pdb/PDB_ID.pdb" \
        -jar /api/genome-nexus-api.war
