# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## 2026 December

### Fixed

- prevent clobbering of VCF names in `rnaseq_variant_calling` [#349](https://github.com/stjudecloud/workflows/pull/349)
- `rnaseq-core` and `rnaseq-standard-fastq` now support single-end input (no `read_two_fastqs_gz`), which failed at `zip` and, with trimming, picked the wrong fastp output
- `rnaseq-standard-fastq` keeps the whole FASTQ name when subsampling, so read group IDs after the read number are no longer dropped from the file names

## 2026 November

### Changed

- Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)

## 2026 September

### Changed

- Adapted to `data_structures/read_group.wdl`'s `read_group_to_string` workflow outputs becoming truly optional; results are now unwrapped with `select_all`/`select_first` at call sites [#282](https://github.com/stjudecloud/workflows/pull/282)

## 2026 August

### Changed

- Enforced non-empty qualifiers on `Array[*]` types that cannot be empty [#328](https://github.com/stjudecloud/workflows/pull/328)

## 2026 January

### Removed

- Removed the long deprecated and unused `ESTIMATE.wdl` tool [#292](https://github.com/stjudecloud/workflows/pull/292)

## 2025 July

### Added

- Added `fastp` QC and optional read trimming (also from `fastp`) [#247](https://github.com/stjudecloud/workflows/pull/247).
- Added read group validation [#235](https://github.com/stjudecloud/workflows/pull/235).

### Fixed

- FASTQ entrypoint now specifies that FASTQ and read group record inputs must be non-empty [#235](https://github.com/stjudecloud/workflows/pull/235).
  - immediately reverted in [#240](https://github.com/stjudecloud/workflows/pull/240).

### Changed

- "validation tasks" no longer have output sections [#240](https://github.com/stjudecloud/workflows/pull/240).
- "lightweight tasks" now rely on the WDL spec's default `memory` and `disks` values instead of manually specifying something arbitrary [#240](https://github.com/stjudecloud/workflows/pull/240).
- Added `after` clauses to many calls to prevent wasted compute on validation failures [#235](https://github.com/stjudecloud/workflows/pull/235).

## 2025 May

### Changed

- Allow nested inputs in `rnaseq-variant-calling` [#229](https://github.com/stjudecloud/workflows/pull/229).

## 2025 February

### Added

- Added a default `prefix` calculation for `rnaseq-standard-fastq` and `rnaseq-core` [#220](https://github.com/stjudecloud/workflows/pull/220).

## 2025 January

### Changed

- `rnaseq-core` now takes an `Array[String]` for the `read_groups` param instead of a single `String` [#205](https://github.com/stjudecloud/workflows/pull/205).
