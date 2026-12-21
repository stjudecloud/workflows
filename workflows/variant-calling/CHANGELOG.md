# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## Unreleased

### Added

* `haplotype_caller_dragen` workflow: single-sample germline calling with GATK HaplotypeCaller in DRAGEN-GATK mode, following the WARP germline pipeline's maximum-quality mode. `gatk4.calibrate_dragstr_model` runs on the BAM (with the reference's STR table from `gatk4.compose_str_table`). HaplotypeCaller then runs with `--dragen-mode`, the DRAGstr parameters and soft-clipped bases, scattered over `interval_list` (`scatter_count`, default 23). The parts are merged with `picard.merge_vcfs`, and `gatk4.variant_filtration` applies the DRAGEN hard filter (`DRAGENHardQUAL`: `QUAL < 10.4139`; SNP cluster filter off). No BQSR, joint genotyping or VQSR. dbSNP is optional.

### Changed

* `mutect2` workflow follows the GATK somatic best practice more closely:
  * New optional `calling_interval_list` input (Picard interval list), `scatter_count` (default 24) and `scatter_subdivision_mode` (default `INTERVAL_SUBDIVISION`, which may split intervals, as GATK SplitIntervals does). When `calling_interval_list` is given, the list is split with `picard.scatter_interval_list` and Mutect2 runs once per part. The parts are gathered with `picard.merge_vcfs` and `mutect2.merge_mutect_stats`. Without it, Mutect2 still runs as a single job over the whole genome.
  * `mutect2.learn_read_orientation_model` now runs on Mutect2's F1R2 counts, and its priors are passed to `filter_mutect` (`--ob-priors`), so FilterMutectCalls also filters read-orientation (e.g. FFPE, OxoG) artifacts. Filtered calls can therefore differ from earlier runs.

### Fixed

* `haplotype_caller` workflow: every scattered HaplotypeCaller job was given the full `interval_list` rather than its own part from `picard.scatter_interval_list`. Each of the 23 jobs called the whole region and the merged gVCF held each record 23 times. Each job now gets its own part and a distinct output prefix (`<prefix>.<index>`).

## Changed

* Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)

## 2026 September

### Added

* mutect2 somatic variant calling pipeline workflow [#282](https://github.com/stjudecloud/workflows/pull/282)
* HaplotypeCaller germline variant calling pipeline workflow [#282](https://github.com/stjudecloud/workflows/pull/282)
