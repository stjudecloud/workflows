# Input Files used for testing

All the files in this directory were either randomly generated or sourced from publicly available genomic data. Many of the files have been downsampled to make them a manageable size for storing in a Git repository (using `git-lfs`) and to enable quick test execution in our CI. For the most part, these files are not representative of any meaningful scientific data and should be considered as mocked data only suitable for the purpose of generic testing.

The following list is sorted alphabetically:

## test.bwa_aln_pe.chrY_chrM.mutect2.vcf.gz

Unfiltered Mutect2 somatic VCF produced by running `gatk Mutect2` with `test/fixtures/bams/test.bwa_aln_pe.with_variants.chrY_chrM.bam` as the tumor sample and `test/fixtures/bams/test.bwa_aln_pe.chrY_chrM.bam` as the matched normal, against `test/fixtures/reference/GRCh38.chrY_chrM.fa`. Used as the `unfiltered_somatic_vcf` input for the `filter_mutect` task in `tools/mutect2.wdl`.

## test.bwa_aln_pe.chrY_chrM.mutect2.vcf.gz.tbi

Tabix index for `test.bwa_aln_pe.chrY_chrM.mutect2.vcf.gz`.

## test.bwa_aln_pe.chrY_chrM.mutect2.vcf.gz.stats

Mutect2 stats sidecar emitted alongside `test.bwa_aln_pe.chrY_chrM.mutect2.vcf.gz`. Used as the `unfiltered_somatic_vcf_stats` input for the `filter_mutect` task.

## test.chrY.sv.split_deletion.vcf.gz

Copy of `test.chrY.sv.vcf.gz` in which the 200 bp homozygous deletion is split into two adjacent 100 bp deletions: the same haplotype, written differently. `truvari bench` scores it as 1 FN + 2 FP, and `truvari refine` reconciles it. Used by the `refine_split_deletion` test in `tools/test/truvari.yaml`.

## test.chrY.sv.split_deletion.vcf.gz.tbi

Tabix index for `test.chrY.sv.split_deletion.vcf.gz`.

## test.chrY.sv.vcf.gz

Synthetic, sequence-resolved SV VCF on `chrY` (outside the PARs): 4 deletions (60 and 200 bp) and 4 insertions (120 and 300 bp) with `GT`, plus one `ALT=*` record that `bcftools.view` with `exclude = 'ALT="*"'` must drop. The REF alleles match `test/fixtures/reference/GRCh38.chrY_chrM.fa`. Mock data only. Used by `tools/test/truvari.yaml` and `tools/test/bcftools.yaml`.

## test.chrY.sv.vcf.gz.tbi

Tabix index for `test.chrY.sv.vcf.gz`.

## test.chrY_chrM.variants.vcf.gz

Synthetic, left-normalized VCF of 40 PASS variants (24 SNVs; 16 two-base insertions and deletions) on `chrY` (outside the PARs) and `chrM`, with `GT` set. The REF alleles match `test/fixtures/reference/GRCh38.chrY_chrM.fa`. It was generated with a seeded random script, so it is mock data only. It is used for the hap.py and som.py self-comparison tests in `tools/test/happy.yaml`.

## test.chrY_chrM.variants.vcf.gz.tbi

Tabix index for `test.chrY_chrM.variants.vcf.gz`.

## test1.vcf.gz

Single position VCF file

## test1.vcf.gz.tbi

Index file for `test1.vcf.gz`.

## test2.vcf.gz

Single position VCF file

## test2.vcf.gz.tbi

Index file for `test2.vcf.gz`.

## testY.vcf.gz

Single position VCF file on `chrY`

## testY.vcf.gz.tbi

Index file for `testY.vcf.gz`.