# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## Changed

- Updated all WDL to v1.4 and pointed imports at the new tool and data structure module layout (`tools/<name>/<name>.wdl`); Sprocket is the only supported engine [#318](https://github.com/stjudecloud/workflows/pull/318)
- Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)

## 2026 May

### Added

- `quality_check_standard` workflow: optional FASTQ analysis via new input `run_fastq_analysis`, allowing callers to skip BAM-to-FASTQ conversion and FASTQ-level tools (Kraken2, fastp, librarian) ([#315](https://github.com/stjudecloud/workflows/pull/315))

## 2025 September

### Changed

- Updated to the latest MultiQC (v1.31) which stabilized the `.parquet` output format file [#264](https://github.com/stjudecloud/workflows/pull/264).

## 2025 August

### Changed

- Updated to the latest version of MultiQC (v1.30) and refactored the QC output section to be more structured [#258](https://github.com/stjudecloud/workflows/pull/258).

## 2025 July

### Changed

- replaced `fastqc` with `fastp` [#247](https://github.com/stjudecloud/workflows/pull/247).
- "lightweight tasks" now rely on the WDL spec's default `memory` and `disks` values instead of manually specifying something arbitrary [#240](https://github.com/stjudecloud/workflows/pull/240).

### Removed

- removed all uses of non-empty (`+`) array qualifier [#240](https://github.com/stjudecloud/workflows/pull/240).

## 2025 May

### Fixed

- Replace an object to struct coercion with the proper struct type [#229](https://github.com/stjudecloud/workflows/pull/229).
