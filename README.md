
# Calling SNPs and InDels across the MHC region, full lenght haplotytes, and HLA alleles from Illumina short-read whole-genome sequencing (WGS) data
Version 3.0 (December 11th, 2026)

Authors:
- Erick C. Castelli (erick.castelli@unesp.br)
- Nayane S. Brito Silva (nayane.brito@unesp.br)
- Heloisa S. Andrade (heloandrade96@ib.usp.br)


> [!IMPORTANT]
> This version of the workflow supports only Illumina WGS data and is intended for use with hundreds to thousands of samples simultaneously. If you are interested only in HLA SNPs and alleles (not the full MHC region), are processing only a few samples, or are processing Exome or Nanopore data, please use the [hla-mapper v5 workflow](https://github.com/erickcastelli/hla-mapper).

## Summary

* [Important notes and data compatibility](#important-notes-and-data-compatibility)
* [Dependences](#dependences)
* [Step 0: Downloading and Extracting sequencing MHC data from WGS](#step-0-downloading-and-extracting-sequencing-mhc-data-from-wgs)
* [Step 1: Using hla-mapper to get unbiased read alignment for HLA genes](#step-1-using-hla-mapper-to-get-unbiased-read-alignment-for-hla-genes)
* [Step 2: Marking duplicate reads](#step-2---marking-duplicate-reads)
* [Step 3: Variant call using GATK 4](#step-3---variant-call-using-gatk-4)
* [Step 4: Variant refinement](#step-4---variant-refinement)
* [Step 5: Calling phasing sets directly from the sequencing data](#step-5---calling-phasing-sets-directly-from-the-sequencing-data)
* [Step 6: Normalize WhatsHap VCF to a biallelic VCF](#step-6---normalize-whatshap-vcf-to-a-biallelic-vcf)
* [Step 7: Calling haplotypes](#step-7---calling-haplotypes)
* [Step 8: Convert the biallelic VCF to multi-allelic VCF](#step-8---convert-the-biallelic-vcf-to-multi-allelic-vcf)
* [Step 9: Calling complete sequences and HLA alleles](#step-9---calling-complete-sequences-and-hla-alleles)
* [Step 10: Checking the alleles](#step-10---checking-the-alleles)


## Important notes and data compatibility:
This pipeline was designed to call SNPs and InDels in the MHC region, phase them to obtain extended haplotypes, and call HLA alleles directly from the phased VCF data.

Data compatibility: This tutorial supports Illumina whole-genome sequencing (WGS) and can process many (thousands) of samples simultaneously. For exomes, amplicons, and Oxford Nanopore data, please use the [hla-mapper v5 workflow](https://github.com/erickcastelli/hla-mapper).


System compatibility: Linux. We have tested with Ubuntu 22.04. Other versions might be compatible.

Read depth: please note that read depth is essential. We recommend coverage of at least 30x for the Illumina WGS. 

Read size: you will get better results with a read size larger than 100 nucleotides and paired-end sequencing, although the pipeline also supports single-end sequencing data. We recommend a minimum of 2 x 150bp.

Sample size: The minimum sample size we have tested is 150 samples. If you need to process small sample sizes or just one sample, please use the [hla-mapper v5 workflow](https://github.com/erickcastelli/hla-mapper). 

[Back to Summary](#summary)


## Dependences
The following list includes all software used in this pipeline and their specified versions. Newer or older versions might also work, but we haven't tested them.

hla-mapper v4 or v5 (https://github.com/erickcastelli/hla-mapper)

GATK, 4.2.0 or higher (https://gatk.broadinstitute.org/hc/en-us)

WhatsHap, 2.2 or higher (https://whatshap.readthedocs.io/en/latest/)

vcfx 2 (https://github.com/erickcastelli/vcfx)

shapeit4 (https://odelaneau.github.io/shapeit4/)

samtools, 1.19 or higher (version 1.13 was used in Steps 6 and 8)(http://samtools.sourceforge.net)

BWA, 0.7.17 (https://sourceforge.net/projects/bio-bwa/files/)

bcftools 1.19 or higher (http://samtools.github.io/bcftools/)

IGV, any version (https://software.broadinstitute.org/software/igv/)

vcftools, any version (https://vcftools.sourceforge.net/) 

Emboss, 6.6 (https://emboss.sourceforge.net/download/) 

BGZIP and TABIX

[Back to Summary](#summary)

## STEP 0: Downloading and Extracting sequencing MHC data from WGS
When working with whole-genome sequencing data already aligned to a reference genome, reads from highly polymorphic regions such as the MHC may be misaligned to other genomic locations or not aligned at all. In paired-end data, this can result in discordant pairs, where one read maps to the MHC region while its mate maps elsewhere.

The following steps are recommended to ensure that all read pairs associated with the MHC region are fully recovered.

To achieve this, a BED file defining MHC coordinates is used to extract the names of reads mapped to this region. These read identifiers are then used to retrieve all corresponding reads from the original CRAM/BAM file, ensuring both mates are included, even if one is mapped to a different chromosome or remains unmapped.

These reads are then combined and used to generate a reduced BAM file for downstream analyses.

Please check [/support/](./support) for potentially useful files. All files assume your BAM files contain reads aligned to the hg38 reference genome.

1. Extract read names mapped to the MHC region
> samtools view -@ <threads> -ML MHC.bed -T reference.fa sample.cram | cut -f1 > sample.readlist-mapped.txt

2. Extract read names from unmapped reads
> samtools view -@ <threads> -f 4 -T reference.fa sample.cram | cut -f1 > sample.readlist-unmapped.txt

3. Combine mapped and unmapped reads into a single list
> cat sample.readlist-mapped.txt sample.readlist-unmapped.txt | sort | uniq > sample.readlist.txt

4. Extract selected reads into a BAM file
> samtools view -@ <threads> -T reference.fa -hb -N sample.readlist.txt -o sample.MHC_KIR_NKG.bam sample.cram

5. Index the resulting BAM file
> samtools index -@ <threads> sample.MHC_KIR_NKG.bam

[Back to Summary](#summary)



## STEP 1: Using hla-mapper to get unbiased read alignment for HLA genes
This step is essential. You won't retrieve accurate genotypes in HLA genes unless you use an alignment method tailored for these genes.
 
hla-mapper supports many genes in the MHC region. Please check its website for instructions (www.castelli-lab.net/apps/hla-mapper)

If you already have a BAM file aligned to the human reference genome hg38 (as in step 0), you may skip the first part and go directly to the hla-mapper part. 
Download a copy of the human reference genome (hg38) and prepare it for BWA. We recommend using a reference genome with the "chr" annotation for chromosomes, such as hg38DH used in the 1000Genomes project. All the scripts in this pipeline were designed for a reference genome with "chr6".

Prepare it for BWA:

> bwa index reference_genome

Using BWA MEM, map your reads against the reference genome, and sort it. You should include the sample name with the "-R" option, such as in the following example:

> bwa mem -R '@RG\tID:foo\tSM:foo' reference_genome R1.fastq R2.fastq | samtools sort - > sample.bam
> samtools index sample.bam

### Running hla-mapper ### 
Get unbiased alignments with hla-mapper4. The sample name should be the same as the one used in the previous BWA step, such as:

For hla-mapper v4:
> hla-mapper dna threads=<threads> bam=<sample.bam> sample=<name> output=<output_folder>

For hla-mapper v5:
> hla-mapper map -threads <threads> -bam <sample.bam> -sample <name> -output <output_folder> --mhc


We used IGV to inspect some hla-mapper BAM files (Sample_Name.adjusted.bam) to ensure everything was correct.


[Back to Summary](#summary)




## STEP 2 - Marking duplicate reads
We marked duplicate reads in the HLA-mapper-adjusted BAM files using Picard MarkDuplicates. The adjusted BAM files (`Sample_Name.adjusted.bam`) were used as input, and duplicate-marked BAM files were generated together with the corresponding metrics files and BAM indexes.

Example command:
> PicardCommandLine MarkDuplicates -I Sample_Name.adjusted.bam -M Sample_Name.metrics.txt -O Sample_Name.adjusted.noduplicate.bam --CREATE_INDEX --VALIDATION_STRINGENCY LENIENT

[Back to Summary](#summary)

## STEP 3 - Variant call using GATK 4
### STEP 3A - Genotype using HaplotypeCaller in the GVCF mode
Due to genotyping errors found throughout the analysis, we genotyped the data in three parts: (i) considering the entire MHC region, (ii) targeting two regions with heterozygotes that were not genotyped with the command used in (i), and (iii) specific SNPs that needed to be genotyped separately.

i. For each sample, we ran GATK HaplotypeCaller in the GVCF mode, as shown in the example below: 
> java -Xmx32g -jar gatk-package-4.2.0.0-local.jar HaplotypeCaller -R chr6.fasta -I Sample_name.adjusted.noduplicate.bam -O output_folder/Sample_name.MHC.g.vcf -L chr6:29700000-33150000 -ERC GVCF --max-num-haplotypes-in-population 256 --native-pair-hmm-threads thread_number --allow-non-unique-kmers-in-ref TRUE

ii. During variant calling with GATK HaplotypeCaller, we observed that some variants in highly polymorphic regions were not properly detected. Visual inspection in IGV showed clear heterozygous sites with balanced read support, but HaplotypeCaller often reported them as homozygous reference.  We resolved this issue by using the parameter --assembly-region-padding 200 for the regions chr6:32664798–32664845 and chr6:32664847–32664947 in the HLA-DQB1 gene (intervals defined in the BED file). This approach improved variant detection in the 1000 Genomes and HGDP datasets. However, this issue was not observed in the SABE dataset, and adding this parameter there led to worse results.
> java -Xmx32g -jar gatk-package-4.5.0.0-local.jar HaplotypeCaller -R chr6.fasta -I mark_duplicate/*.bam -O "sample".g.vcf -L problematic_region.bed -ERC GVCF --max-num-haplotypes-in-population 256 --native-pair-hmm-threads 10 --allow-non-unique-kmers-in-ref TRUE  --assembly-region-padding 200

iii. We also identified errors in other regions, particularly affecting isolated variant sites. For these cases, variant calling was performed separately using specific BED intervals:
chr6:32589645–32589647
chr6:32589656–32589659
chr6:32508254–32508256
chr6:32580248–32580250
> java -Xmx32g -jar gatk-package-4.5.0.0-local.jar HaplotypeCaller -R chr6.fasta -I mark_duplicate/*.bam -O "sample".g.vcf -L problematic_snps-noDQA1.bed -ERC GVCF --max-num-haplotypes-in-population 256 --native-pair-hmm-threads 10 --allow-non-unique-kmers-in-ref TRUE

#### Each of the three gVCF files was processed independently through GenomicsDBImport and joint genotyping before being concatenated into a single VCF file.



### Step 3B - Combine GVCF files 
After processing all samples in GVCF mode, we combined the individual GVCF files using GATK GenomicsDBImport (https://gatk.broadinstitute.org/hc/en-us/articles/360036883491-GenomicsDBImport) to create a single GenomicsDB workspace for downstream joint genotyping.

Example command:
> gatk GenomicsDBImport --genomicsdb-workspace-path DBImport --reference chr6.fasta --tmp-dir tmp -L chr6:29700000-33150000 --batch-size 100 -V sample1.g.vcf -V sample2.g.vcf -V sample3.g.vcf ...

### Step 3C - Genotype GVCF file in a VCF
After importing all GVCF files into the GenomicsDB workspace, we performed joint genotyping using GATK GenotypeGVCFs.

Example command:
> gatk GenotypeGVCFs --reference chr6.fasta -V gendb://DBImport --dbsnp GCF_000001405.40_chr6.gz --output cohort.vcf

#### Concat the VCF files (from genotyping steps i, ii, and iii) and remove specific region
We removed the regions corresponding to the targeted BED intervals from the MHC-wide VCF using bcftools view. The same BED files (problematic_snps-noDQA1.bed and problematic_region.bed) were applied here to exclude these regions.
> bcftools view -T ^problematic_region.bed -Oz -o MHC_noRegion.vcf.gz MHC.vcf.gz
> bcftools view -T ^problematic_snps-noDQA1.bed -Oz -o MHC_noRegion-noSNPs.vcf.gz MHC_noRegion.vcf.gz

The filtered MHC-wide VCF was then concatenated with the VCFs generated from the targeted regions:
> bcftools concat -Oz -o MHC_withRegions_withSNPs.vcf.gz MHC_noRegion-noSNPs.vcf.gz regions.vcf.gz snps.vcf.gz

The concatenated VCF was subsequently sorted using bcftools sort to ensure proper genomic ordering.

[Back to Summary](#summary)



## STEP 4 - Variant refinement
We applied filter procedures to reduce mapping and genotyping artifacts in the MHC region while preserving validated variants.

1. This step is important for the following steps, as it corrects minor encoding errors sometimes introduced by GATK.
> vcftools --vcf VCF_FILE -keep-INFO-all --recode --out VCF_FILE_RECODE

2. We use sed to change any "|" allele separator for "/" in VCF file.
> sed 's/|/\//g' VCF_FILE_RECODE.VCF > VCF_FILE_RECODE_TREATED

3.  Next, we applied vcfx checkpl with gl=0.95 ([www.castelli-lab.net/apps/vcfx](https://github.com/erickcastelli/vcfx)) to introduce missing alleles on genotypes with low likelihood.

4. Additional filtering and normalization steps included:
> bcftools view --trim-alt-alleles input.vcf > trimmed.vcf
> bcftools view --min-ac 1 trimmed.vcf > trimmed.minac.vcf
> bcftools norm -f chr6.fasta trimmed.minac.vcf > normalized.vcf

5. Large structural variant regions were also removed using a predefined BED file of problematic regions **CNV.bed**:
> bcftools view -T ^cnv.bed input.vcf > output.vcf

6. We use GATK VQSR to filter out artifacts. We generated a custom high-confidence training resource using the select_for_VQSR.pl script together with the MHC_frequent.vcf dataset.
The first step generated the recalibration and tranches files:
> gatk VariantRecalibrator -R chr6.fasta -V input.vcf.gz -an QD -an MQ -an MQRankSum -an ReadPosRankSum -an FS -an SOR -mode BOTH -O output.recal --tranches-file output.tranches --resource:local,known=false,training=true,truth=true,prior=15.0 custom_training.vcf.gz --resource:hapmap,known=false,training=true,truth=true,prior=15.0 hapmap.vcf.gz --resource:omni,known=false,training=true,truth=false,prior=12.0 omni.vcf.gz --resource:1000G,known=false,training=true,truth=false,prior=10.0 1000G.vcf.gz --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 dbsnp.vcf.gz --resource:mills,known=false,training=true,truth=false,prior=12.0 mills.vcf.gz --max-gaussians 3

The recalibration model was then applied using:
> gatk ApplyVQSR -R chr6.fasta -V input.vcf.gz -O output.VQSR.vcf.gz --tranches-file output.tranches --recal-file output.recal --mode BOTH --truth-sensitivity-filter-level 99.0

After VQSR, we applied the **filter_after_VQSR.pl** script together with the **MHC_all.vcf dataset.** This step removed variants that failed VQSR filtering while preserving previously validated MHC variants present in the reference dataset.

Additional post-processing filters included the removal of known problematic positions using **known_problems_to_exclude.txt** and removal of problematic intronic regions using **introns_to_remove.bed**.
> bcftools view -T ^introns_to_remove.bed input.vcf > output_noIntrons.vcf
> bcftools view -T ^known_problems_to_exclude.txt output_noIntrons.vcf > output_noIntrons_knwonProblems.vcf

[Back to Summary](#summary)



## STEP 5 - Calling phasing sets directly from the sequencing data
In this step, we inferred phase sets (micro-haplotypes) directly from the sequencing data using WhatsHap. These phase sets were then used in the downstream haplotyping procedure with SHAPEIT4. We performed read-based phasing using the **parallelize_whatshap.pl** script together with a pedigree file to improve phasing accuracy. This script splits the input VCF into single-sample VCF files, runs WhatsHap for each sample in parallel, and merges the phased outputs into a single VCF file. The input for this step was the refined VCF generated in Step 4, together with the duplicate-marked BAM files generated in Step 2

Example command:
> perl parallelize_whatshap.pl -v refined.vcf -p pedigree.ped -b /path/to/mark_duplicate_bams/ -r chr6.fasta -o /path/to/whatshap_output/ -t 10

You will find a whatshap.vcf file in the output folder.
```diff
- Attention: You should copy all the .noduplicate.bam and noduplicate.bam.bai files from each hla-mapper output to the same location, and indicate this location using the -b option.
```

[Back to Summary](#summary)



## STEP 6 - Normalize WhatsHap VCF to a biallelic VCF
> bcftools norm -m-any whatshap.vcf > whatshap.biallelic.vcf

We used bgzip and tabix to compress and index the whatshap.biallelic.vcf file

***Note that we used bcftools v1.13 for this step***

[Back to Summary](#summary)


## STEP 7 - Calling haplotypes
We used shapeit4 to call haplotypes. We followed the instructions described in https://odelaneau.github.io/shapeit4/ 

We used the following command:
> shapeit4 --input whatshap_bialelico.vcf.gz --region chr6 --output whatshap_bialelico_shapeit.vcf --thread 20 --mcmc-iterations 10b,1p,1b,1p,1b,1p,1b,1p,10m --sequencing --use-PS 0.0001

The final VCF file is a phased biallelic VCF.

[Back to Summary](#summary)



## STEP 8 - Convert the biallelic VCF to multi-allelic VCF
> bcftools norm -m+any whatshap.biallelic.shapeit.vcf  > whatshap.biallelic.shapeit.multi.vcf

***Note that we used bcftools v1.13 for this step***

[Back to Summary](#summary)



## STEP 9 - Calling complete sequences and HLA alleles
In this step, we reconstructed complete HLA gene sequences from the phased VCF generated in the previous steps and compared them against reference sequences from the IPD-IMGT/HLA database.
We used the provided script *hla-mapper_call_alleles.pl* to generate genomic, CDS, and protein sequences for each phased haplotype, as well as to identify known and potentially novel alleles. Before running the script, we compressed and indexed the phased VCF file using BGZIP and TABIX.

Example command:
> perl hla-mapper_call_alleles.pl -v whatshap.biallelic.shapeit.multi.vcf.gz -p HLA-B -o /path/to/allele_output/ -r chr6.fasta

The **/imgt_db/HLA folder** contains the IPD-IMGT/HLA reference database sequences used during allele identification.

[Back to Summary](#summary)

## STEP 10 - Checking the alleles
At this step, please check the .db.txt file and evaluate whether the data matches your expectations. Are there too many new alleles, and did you not expect that? Maybe an artifact passed the VQSR/vcfx workflow and needs to be manually removed, or something correct didn't pass the filter and needs to be manually recovered. 

For instance, if many samples have the same new allele, you may inspect the BAM file for one of these samples and the VCF in IGV to see whether there is a problem. If so, make the necessary adjustments and go back to step 5.

In the `.db.txt` output file, h1 and h2 correspond to the two haplotypes in the phased VCF. Specifically, h1 corresponds to the alleles on the left side of the phase separator (`|`), while h2 corresponds to those on the right side. For example, for a genotype encoded as `0|1`, h1 carries the reference allele and h2 carries the alternative allele. 

[Back to Summary](#summary)
