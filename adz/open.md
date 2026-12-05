# Background

This directory is for Alzheimer's disease related research

*Computations are done using Linux through a UMSL Hellbender VM.*

The series matrix txt files are derived from [NIH's GEO Accession Viewer.](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi)

## In Linux: 

`gunzip GSE_series_matrix.txt.gz`
`grep -n table_begin <GSE_series_matrix.txt>`

`head <number_of_rows_returned> GSE_rows.txt`

Download / ensure you have access to the file to paste the Header Rows
I only keep the necessary ID's and phenotypes for testing. 
The details of how samples are collected can be found in their relevant section.

The Header Rows should be pasted into Excel for readabiltiy


V

The tar zip files were extracted in 
!Sample_characteristics_ch1	diagnosis:_AD
!Sample_title	AD_0001	
!Sample_geo_accession	GSM3403761
!Sample_characteristics_ch1	age:_79

!Sample_characteristics_ch1	Sex:_female
!Sample_characteristics_ch1	apoe4:_0
"ID_REF"	"GSM3403761"

# Previous Results
## A1  -   A3 Data
=============
[GSE120584](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120584): 


"ID_REF"	"GSM3403761"	"GSM3403762"
| Name | Cases | Controls | Discovery (cases + controls) | Validation (cases + controls) |
|---|---|---|---|---|
| A1 | AD (first 288 rows) | NC (all 288) | 192 + 192 | 96 + 96 |

| A2 | AD (first 457 rows) | NC + DLB (288 + 169) | 305 + 305 | 152 + 152 |

| A3 | AD (first 169 rows) | DLB (all 169) | 113 + 113 | 56 + 56 |

I tested A2 resulted in one Module with two miRNA samples having a significant statistical score.

    All of the miRNA samples  pattern    odds ratio: 1.267(0.581,2.761)	Youden J: 0.054	YJ pval: 0.37940 for associations for diseased cases in 'validation/AD_val' when compared to normal controls in 'validation/DLB_val'.
Patterns given in 'network/A3_net_1k.bfs' will be tested for associations.
Youden J p-value less than 0.050000 used for testing significance.

Pattern 1 with 5 analytes	Associated if <0.443	21(37.5%) Cases	18(32.1%) Controls
	odds ratio: 1.267(0.581,2.761)	Youden J: 0.054	YJ pval: 0.37940

## Current study:

 (age, sex and ApoE ε4 carriers)

Mild cognitive impairment (MCI) is a clinical precursor of Alzheimer’s disease (AD). Many MCI subjects convert to AD, although others remain stable as MCI or sometimes return to cognitive normal. 
    [Source]:(https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi)

197 serum Mild Cognitive Impairment (MCI) samples (83 MCI converters: MCI-C and 114 MCI non-converters: MCI-NC)
