# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## Changed

- Updated all WDL to v1.4 and pointed imports at the new tool and data structure module layout (`tools/<name>/<name>.wdl`); Sprocket is the only supported engine [#318](https://github.com/stjudecloud/workflows/pull/318)
- Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)

## 2026 August

### Changed

- Enforced non-empty qualifiers on `Array[*]` types that cannot be empty [#328](https://github.com/stjudecloud/workflows/pull/328)

## 2026 February

### Added

- Now outputs list of probes that map to sex chromosomes [#283](https://github.com/stjudecloud/workflows/pull/283)
- Pipeline writes out the list of filtered probes [#283](https://github.com/stjudecloud/workflows/pull/283)
- Pipeline writes out list of probes that are affected by SNPs [#283](https://github.com/stjudecloud/workflows/pull/283)
- Pipeline writes out list of probes that were filtered for not mapping to genomic coordinates [#283](https://github.com/stjudecloud/workflows/pull/283)

### Changed

- Converted size checks to GB from GiB [#302](https://github.com/stjudecloud/workflows/pull/302)

## 2025 September

### Added

- Now computes a per-sample [detection value](https://www.rdocumentation.org/packages/minfi/versions/1.18.4/topics/detectionP) for each probe and provides functionality to filter based on the fraction of a cohort with p-values exceeding a threshold [#262](https://github.com/stjudecloud/workflows/pull/262)

## 2025 August

### Changed

- Beta value matrix now retains sample names as column names [#259](https://github.com/stjudecloud/workflows/pull/259)

## 2025 July

### Changed

- "lightweight tasks" now rely on the WDL spec's default `memory` and `disks` values instead of manually specifying something arbitrary [#240](https://github.com/stjudecloud/workflows/pull/240).

### Removed

- removed all uses of non-empty (`+`) array qualifier [#240](https://github.com/stjudecloud/workflows/pull/240).

## 2025 May

### Changed

- Allow nested inputs [#229](https://github.com/stjudecloud/workflows/pull/229)
