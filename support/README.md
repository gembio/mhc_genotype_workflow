
## Collection of scripts and files for HLA genotyping and allele calling based on a phased VCF. 

Please check the main README file for instructions.

- MHC.select.vcf.gz and MHC.select.vcf.gz.tbi (for GATK VQSR)

- filter_after_VQSR.pl and MHC_All.vcf (for filtering out artefacts)

- parallelize_whatshap.pl (to run whatshap in multiple cores)

- call_alleles.zip (please unzip - for allele calling)

- CNV.bed (Regions with known copy number variation that are removed from the analysis)

- introns_to_remove.bed (introns from HLA-DRB1 and HLA-DQB1 genes with large InDels)

- known_problems_to_exclude.txt 

- The reference sequence related to chr6 from hg38 should be downloaded [here](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr6.fa.gz) or isolated from the full hg38 reference genome.
