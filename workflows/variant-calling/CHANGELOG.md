# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## 2026 December

### Fixed

* `haplotype_caller` now scatters HaplotypeCaller over the split interval lists (previously every shard called the full interval list) and gives each shard its own output name [#348](https://github.com/stjudecloud/workflows/issues/348)
* `haplotype_caller` skips VQSR when `resources` is empty (VariantRecalibrator fails without training resources, so germline evaluation failed with default inputs). `recalibrated_vcf` and `recalibrated_vcf_index` are now optional.
* `haplotype_caller` names the merged gVCF `<prefix>.g.vcf.gz` and the genotyped VCF `<prefix>.vcf.gz` (they had each other's extensions), adds a `scatter_count` input, and allows nested inputs
* `mutect2`: `normal_sample_name` and `tumor_sample_name` are now optional; the normal sample name is read from the BAM when not given (the old default, the BAM file name, only worked when it matched the `SM` tag)

## Changed

* Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)

## 2026 September

### Added

* mutect2 somatic variant calling pipeline workflow [#282](https://github.com/stjudecloud/workflows/pull/282)
* HaplotypeCaller germline variant calling pipeline workflow [#282](https://github.com/stjudecloud/workflows/pull/282)
