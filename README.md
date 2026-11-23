MutationEffect is a tool for interpretation of genomic variants.
Algorith description [docs/DESCRIPTION.md](https://github.com/genespace-ru/mutationeffect/blob/main/docs/DESCRIPTION.md)

# Prerequisites

### 1. Java

### 2. Variant Effect Predictor (VEP)

#### VEP Installation

```bash
git clone https://github.com/Ensembl/ensembl-vep.git
cd ensembl-vep
git pull
git checkout release/104
perl INSTALL.pl
```


# Build application
```bash
./build
```

# Download required data
```bash
./download_data_bundle.sh
```


# Run example

Input in VCF format
```bash
cat test-data/1/test.vcf 
##fileformat=VCFv4.2
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO
13      113149093       test1   G       A       .       PASS    .

java -cp target/*.jar ru.biosoft.mutationeffect.Main -i test-data/1/test.vcf -o  test-data/1/out/
```

Check results
```bash
ls test-data/1/out/
result.json  vep_input.vcf  vep_output.txt  vep.stderr  vep.stdout

cat test-data/1/out/result.json

[

{
    "autoId": 1,
    "id": "test1",
    "chr": "13",
    "pos": 113149093,
    "ref": "G",
    "alt": "A",
    "attrs": [
        {
            "name": "VEP",
            "value": {
                "geneSymbol": "F10",
                "transcriptId": "NM_000504.4",
                "canonical": true,
                "pick": "1",
                "consequence": "stop_gained",
                "hgvs_c": "NM_000504.4:c.1043G>A",
                "hgvs_p": "NP_000495.1:p.Trp348Ter",
                "hgvs_g": "13:g.113149093G>A",
                "exon": "8/8",
                "intron": "-"
            }
        },
        {
            "name": "AlteredRegionIsFunctional",
            "value": {
                "isFunctional": false,
                "description": "<b>6</b> ClinVar pathogenic missense variant(s) and <b>1</b> benign missense variant(s) are found in <b>Peptidase S1</b> domain (amino acids 235-467 on protein <a href=\"https://www.uniprot.org/uniprot/P00742\">P00742</a>).\n"
            }
        },
        {
            "name": "LOF_are_frequent_in_population",
            "value": {
                "value": false,
                "description": "No LOF variant is found or the LOF variant dosen't exist in gnomAD."
            }
        },
        {   
            "name": "NMD",
            "value": {
                "isNMDTarget": false,
                "transcript": "NM_000504.4"
            }
        },
        {   
            "name": "PercentOfProteinRemoved",
            "value": 28.834355828220858
        },
        {   
            "name": "PVS1",
            "value": {
                "criterion": "NF5",
                "strength_raw": "STRONG",
                "strength": "MODERATE",
                "gene": "F10"
            }
        }
    ]
}]
