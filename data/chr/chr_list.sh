wget -O hg38_ucsc_chrs.txt https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes

mysql -uanonymous -hensembldb.ensembl.org homo_sapiens_core_115_38 < chr_list_ensembl.sql | tail -n +2 > hg38_ensembl_chrs.txt
