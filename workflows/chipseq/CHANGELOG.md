# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## Changed

- Updated all WDL to v1.4 and pointed imports at the new tool and data structure module layout (`tools/<name>/<name>.wdl`); Sprocket is the only supported engine [#318](https://github.com/stjudecloud/workflows/pull/318)
- Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)

## 2026 September

### Changed

- Adapted to `data_structures/read_group.wdl`'s `read_group_to_string` workflow outputs becoming truly optional; results are now unwrapped with `select_first` at call sites [#282](https://github.com/stjudecloud/workflows/pull/282)

## 2026 August

### Changed

- Enforced non-empty qualifiers on `Array[*]` types that cannot be empty [#328](https://github.com/stjudecloud/workflows/pull/328)

## 2025 July

### Added

- Added `fastp` QC and optional read trimming (also from `fastp`) [#247](https://github.com/stjudecloud/workflows/pull/247).
- Added read group validation [#235](https://github.com/stjudecloud/workflows/pull/235).

### Changed

- Added `after` clauses to many calls to prevent wasted compute on validation failures [#235](https://github.com/stjudecloud/workflows/pull/235).

### Removed

- Removed `ngsderive readlen` call that wasn't being output [#235](https://github.com/stjudecloud/workflows/pull/235).
