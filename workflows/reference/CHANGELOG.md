# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## Unreleased

### Added

- `dnaseq-reference` workflow: builds the FASTA index, sequence dictionary, BWA, BWA-MEM2, minimap2 (`sr` minimizers), DRAGMAP and optional vg indexes plus the GATK STR table from a single checksum-verified FASTA
- Inputs for GRCh38 no-alt + hs38d1 (`dnaseq-reference-inputs.json`) and GRCh38 no-alt (`dnaseq-reference-no-decoy-inputs.json`)
- `benchmark-resources` workflow and inputs for GIAB HG002 v4.2.1, CMRG v1.00 and genome stratifications v3.6 (GRCh38)

## Changed

- Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)

## 2025 July

### Changed

- Building the `kraken_db` output of `qc-reference` is now optional [#238](https://github.com/stjudecloud/workflows/pull/238).
