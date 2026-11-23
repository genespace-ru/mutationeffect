

# DisruptedSpliceSiteCalc

Checks whether variant leads to the disruption of the site of splicing (either donor site or acceptor site).
It applies to the variants annotated as "splice_donor" or "splice acceptor" by the VEPCalculator.

For the donor splice site it extracts the DNA sequence around the exon/intron junction:
3 bases from exon part and 6 bases from intron part as shown below

```
 5'-EEEEEEEIIIIIIIIII-3'
    ....+++++++++....
```
Then it compares reference sequence of this donor splice site region to the alternative sequence (sequence after mutation) by computing maxent score for both of them.

Maxent score is a score computed by the maxentscan algorithm described in "Yeo G and Burge C.B., Maximum Entropy Modeling of Short Sequence Motifs with Applications to RNA Splicing Signals, RECOMB 2003"

Similarly, for the acceptor splice site it uses DNA sequence around the intron/exon junction:

20 bases from intron part and 3 bases from exon part as shown below

```
  5'-IIIIIIIIIIIIIIIIIIIIIIIIIEEEEEEEE-3'
     .....+++++++++++++++++++++++..... 
```

Then it compares reference sequence of this acceptor splice site region to the alternative sequence (sequence after mutation) by computing maxent score for both of them.

The splice site is considered disrupted if maxent score afted mutation drops below 3 in absolute value and below 70% of the value computed on the reference sequence.

Notes:
  * In the case of insertion or deletion overlapping splice site it is always considered disrupted
  * Only mutations in the 2 base region of an intron boundary are considered due to the VEPCalculator (see https://jun2026.archive.ensembl.org/info/genome/variation/prediction/predicted_data.html#consequences).
    This is consistent with PVS1 criteria, but should be accounted when using this code for other criteria.

Example result for the mutation in the hg38 gene PEX10 chr1:2406483 C>G
```json
{
 "isDistupted": true,
 "maxentFoldChange": 0.1,
 "maxentRefScore": 9.16,
 "maxentAltScore": 0.89,
 "type": "donor",
 "refseq": "aagGTgagg",
 "altseq": "aagCTgagg"
}
```



# CrypticSpliceSiteCalc

Cryptic splice site is a splice site near canonical splice site that in the case of canonical splice site disruption can take over the function.
This calculcator searches cryptic splice sites in the region [-50,+50] near the mutated canonical splice site.
During the scan it computes maxent score for the splice site candidate and report cryptic splice site if it passes following criteria:
 1. The sequence of 2 base region did not changed (as compared to the site that was disrupted) or changes to the canonical motif (GT for donor and AG for acceptor site).
 2. Absolute value of maxent score greater then 1.
 3. Maxent score greater then 70% of the original splice site maxent score or absolute value of maxentscore greater then 3.

Finally cryptic splice site is checked for validity to ensure that it is located in accordance with the opposite donor or acceptor site to produce intron.


Notes:
  * Insertion/deletion variants are not handled properly
  * Outputs only one cryptic splice site (first site passing criteria during scan of [-50,+50] window).
  * It the first found cryptic splice site is not valid, no more sites will be checked. This may cause bad effects on ExonSkippingCalc.

Example result for the mutation in the hg38 chr1:2406483 C>G
```json
{
  "exists": true,
  "pos": 2406472,
  "context": "gagGTggga",
  "maxentScore": 4.295888649535493
}
```



# ExonSkippingCalc

If the splice site is disrupted and there are no cryptic splice sites capable of taking over the function of the damaged site, exon skipping may occur.
This calculator takes results from the  DisruptedSpliceSiteCalc and CrypticSpliceSiteCalc and decide whether exon skipping may occur.
Additionaly it computes skipped exon id and the length of skipped coding sequence.

Example result for the hg38 chr1:2406718 A>G variant.
```json
{
  "occurs": true,
  "skippedExonId": 4, // First exon is numbered 1 in 5' to 3' RNA direction
  "skippedCodingLength": 176 // Number of protein coding nucleotides skipped due to this exon skipping (untranslated regions of mRNA are not counted)
}
```

# NMDCalc

Nonsense-mediated mRNA decay degrades mRNA containing a stop codon in the wrong place, thereby protecting the cell from the synthesis of truncated proteins.
This calculator checks whether mutated transcript may undergo NMD.
NMDCalc takes into account only "stop_gained" and "frameshift" annotated by the VEP, other consequence types handled elsewere (see  SpliceVariantLeadsToNMDCalc for example)

NMDCalc believes that NMD is not occurs if the premature termination codon occurs in the 3’ most exon or within the 3’-most 50 nucleotides of the penultimate exon.
Otherwise transcript reported as NMD target.

Example result for the frameshift mutation in the hg38 chr1:2406858 G>GC
```json
{
  "isNMDTarget": true,
  "transcript": "NM_002617.4"
}
```

# PercentOfProteinRemoved
This calculator simple computes the percent of protein removed due to stop gain or frameshift.
Notes: deletion and splicing are not handled here.

Example result for the frameshift mutation in the hg38 chr1:2406858 G>GC
```json
{    
  "name": "PercentOfProteinRemoved",
  "value": 34.862385321100916
}
```

# StartLoss

This calculator annotates start_lost variants found by VEP.
First, it is checked whether any alternative start codons are present in the gene/transcript database.
Secondly, a search for an ATG start codon is performed downstream of the original start codon.
Third, it lookup known pathogenic variants in the protein region that would be lost if translated from ATG found in previuos step.
TODO: source of pathogenic variants?

Example result for the hg38 chr1:2412500 C>G:
```json
[
  {   
      "name": "KnownAltStartCodons",
      "value": true
  },
  {   
      "name": "ClosestPotentialInFrameStartCodon",
      "value": {
  	"cDNAPos": 432,
  	"genomicPos": 2408618,
  	"pathogenicVariantsUpstream": 0
      }
  }
]
```


# FunctionalRegion

This calculator checks wheter mutated region is important for protein function. Specificaly it take following steps:

1. Take coordinates of mutation. If this is stop_gained or frameshift mutation take the coordinates of affected region (from mutation to the end of transcript).
2. Overlap region affected by the mutation with
    *expert curated regions
    *mutational hotspots
    *database of functional domains


# LOFAreFrequentInPopulationCalc

This calculator computes mutation frequency in the population of exon affected by the mutation.
Specifically it constructs genomic region around mutation +/- 5bp and lookup this region in the GnomAD database.
If the value of maximum LOF population frequency in exon exceed  0.1% the variant is annotated as LOF_are_frequent_in_population=true.

# PercentOfProteinRemovedBySpliceVariant

This calculator computes the percent of protein removed due to the splice site variant. It uses results from DisruptedSpliceSiteCalc, CrypticSpliceSiteCalc and ExonSkippingCalc.

Specifically, for exon skipping variant it simply computes the length of skipped exon relative to the CDS length.
If the cryptic splice site was found it computes the length of the new protein and compares to the original length.
If the cryptic splice site was located upstream and the protein was extended rather then truncated this calculator reports PercentOFProteinRemoved=0%.

# SpliceVariantIsCriticalToProteinFunction
This calulator defines whether this splice site variant is critical to protein function.

It uses results from DisruptedSpliceSiteCalc, CrypticSpliceSiteCalc and ExonSkippingCalc.

If the splice site was not disrupted according to the DisruptedSpliceSiteCalc it reports that mutation is not critical.

Otherwise if the cryptic splice site was found by CrypticSpliceSiteCalc we compute the region affected by the mutation. If the mutation leads to the frameshift the affected region extends to the end of coding sequence.
This region is then checked with the FunctionalRegion calculator.

# SpliceVariantLeadsToNMDCalc

This calculator analyze mutation in the site of splicing and checks whether it may lead to Nonsense-mediated decay.
It uses results of SpliceVariantPreservesReadingFrameCalc, ExonSkippingCalc, CrypticSpliceSiteCalc and DisruptedSpliceSiteCalc.

First, it is checked whether the reading frame is preserved. If so, it is assumed that NMD will not occur.

Second, in the case of cryptic splice existance, as annotated by CrypticSpliseSiteCalc, it computes the new coding sequence and position of the stop codon.
If a stop codon is not detected in the mutated sequence, or if it is located upstream of the last 50 base pairs of the penultimate exon, the variant is annotated as a target for NMD.

Thirdly, if, according to the ExonSkippingCalc algorithm, an exon is skipped, and the skipped exon is the last or the penultimate one, it is assumed that NMD will not occur in this case.

In all other cases the variant is annotated as leading to NMD.

Example result of mutation in hg38 chr1:926014 G>A
```json
[
        {    
            "name": "VEP",
            "value": {
                "geneSymbol": "SAMD11",
                "transcriptId": "NM_001385641.1",
                "canonical": false,
                "pick": "-",
                "consequence": "splice_donor",
                "hgvs_c": "NM_001385641.1:c.609+1G>A",
                "hgvs_p": "-",
                "hgvs_g": "1:g.926014G>A",
                "exon": "-",
                "intron": "2/13"
            }
        },
        {    
            "name": "DisruptedSpliceSite",
            "value": {
                "isDistupted": true,
                "maxentFoldChange": -0.5,
                "maxentRefScore": 5.46,
                "maxentAltScore": -2.72,
                "type": "donor",
                "refseq": "gtgGTgaga",
                "altseq": "gtgATgaga"
            }
        },
        {
            "name": "CrypticSpliceSite",
            "value": {
                "exists": false
            }
        },
        {
            "name": "ExonSkipping",
            "value": {
                "occurs": true,
                "skippedExonId": 2,
                "skippedCodingLength": 92
            }
        },
        {
            "name": "SpliceVariantPreservesReadingFrame",
            "value": false
        },
        {
            "name": "SpliceVariantLeadsToNMD",
            "value": true
        }
]
```


# SpliceVariantPreservesReadingFrameCalc
This calculator computes wheter mutation of splice site will preserve reading frame or not.
It uses results of DisruptedSpliceSiteCalc CrypticSpliceSiteCalc and ExonSkippingCalc.
If the original splice site was not disrupted according tgo the DisruptedSpliceSiteCalc the reading frame is not changed.
In the case of exon skipping, the reading frame is preserved if and only if the length of skipped exon is a multiple of three.
Similarly in the case of cryptic splice site usage the change in the length of transcript is used to determine the change in the reading frame.

Example result of mutationi in hg38 chr1:926014 G>A
```json
{
  "name": "SpliceVariantPreservesReadingFrame",
  "value": false
}
```


# VEPCalculator
This calculator runs Variant Effect Predictor (VEP) program on the input variants. Results from this calculator are used by many other variant attribute calculators.

The VEP is launched with the following parameters:
```
vep
--offline --refseq --use_given_ref --dir_cache [vepCache] --species homo_sapiens --assembly [assembly] --fork 4 
--canonical --flag_pick --hgvs --hgvsg --symbol --distance 500
--exclude_predicted --lookup_ref --numbers --force
--input_file [input_vcf] --output_file [out_file]
--no_stats --tab --fields "Uploaded_variation,SYMBOL,Feature,CANONICAL,PICK,Consequence,HGVSc,HGVSp,HGVSg,EXON,INTRON"
```

VEP outputs all consequences for all transcripts overlapping variant. For the furhter analysis we choose results from the one "main" transcript of a gene with the strongest variant consequence.

Example result of mutation in hg38 chr16:72788694 T>C
```json
        {   
            "name": "VEP",
            "value": {
                "geneSymbol": "ZFHX3",
                "transcriptId": "NM_006885.4",
                "canonical": true,
                "pick": "1",
                "consequence": "synonymous",
                "hgvs_c": "NM_006885.4:c.9582A>G",
                "hgvs_p": "NP_008816.3:p.Gln3194=",
                "hgvs_g": "16:g.72788694T>C",
                "exon": "10/10",
                "intron": "-"
            }
        }

```

# PVS1Calc
This calculator aggregates results of all other variant attribute calculators and output the ACMG strength according to the PVS1 criteria defined in [1,2].  


Example result
```json
[
        {    
            "name": "VEP",
            "value": {
                "geneSymbol": "PEX10",
                "transcriptId": "NM_002617.4",
                "canonical": true,
                "pick": "1",
                "consequence": "stop_gained",
                "hgvs_c": "NM_002617.4:c.882G>A",
                "hgvs_p": "NP_002608.1:p.Trp294Ter",
                "hgvs_g": "1:g.2406514C>T",
                "exon": "5/6",
                "intron": "-"
            }
        },   
        {    
            "name": "AlteredRegionIsFunctional",
            "value": {
                "isFunctional": false,
                "description": "1 ClinVar pathogenic missense variant(s) and 1 benign missense variant(s) are found in RING-type domain (amino acids 273-311)"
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
                "transcript": "NM_002617.4"
            }
        },  
        {    
            "name": "PercentOfProteinRemoved",
            "value": 10.091743119266056
        },  
        {    
            "name": "PVS1",
            "value": {
                "criterion": "NF5",
                "strength_raw": "STRONG",
                "strength": "STRONG",
                "gene": "PEX10"
            }
        }
    ]
```

# References

1. Richards S, Aziz N, Bale S, Bick D, Das S, Gastier-Foster J, Grody WW, Hegde M, Lyon E, Spector E, Voelkerding K, Rehm HL; ACMG Laboratory Quality Assurance Committee. Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology. Genet Med. 2015 May;17(5):405-24. doi: 10.1038/gim.2015.30. Epub 2015 Mar 5. PMID: 25741868; PMCID: PMC4544753.
2. Abou Tayoun AN, Pesaran T, DiStefano MT, Oza A, Rehm HL, Biesecker LG, Harrison SM; ClinGen Sequence Variant Interpretation Working Group (ClinGen SVI). Recommendations for interpreting the loss of function PVS1 ACMG/AMP variant criterion. Hum Mutat. 2018 Nov;39(11):1517-1524. doi: 10.1002/humu.23626. Epub 2018 Sep 7. PMID: 30192042; PMCID: PMC6185798.
