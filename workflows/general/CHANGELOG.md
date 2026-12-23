# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## 2026 December

### Fixed

- `samtools-merge`: exactly `max_length` BAMs no longer fail; batches no longer have clashing output names (more than `max_length` BAMs failed with "File exists"); an exact multiple of `max_length` no longer creates an empty batch

## Added

- `concatenate` option to `bam_to_fastqs` to merge the per-read-group FASTQs into a single FASTQ (Single-End) or a single pair of FASTQs (Paired-End)

## Changed

- Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)

## 2026 August

### Changed

- Enforced non-empty qualifiers on `Array[*]` types that cannot be empty [#328](https://github.com/stjudecloud/workflows/pull/328)

## 2025 July

### Fixed

- Single-End mode of `bam_to_fastqs` now works [#247](https://github.com/stjudecloud/workflows/pull/247).
