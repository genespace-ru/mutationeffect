#!/bin/bash -e

wget -O chromAlias.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/chromAlias.txt.gz
zcat chromAlias.txt.gz | awk '/ensembl|assembly/  {print $2"\t"$1}' > hg38_ucsc_to_ensembl.txt
zcat chromAlias.txt.gz | awk '/refseq/  {print $2"\t"$1}' > hg38_ucsc_to_refseq.txt

mysql -uanonymous -hensembldb.ensembl.org homo_sapiens_core_115_38 < hg38_refseq_to_ensembl.sql | tail -n +2 > hg38_refseq_to_ensembl.txt
