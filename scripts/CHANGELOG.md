# Change Log

All notable changes to this project will be documented in this file.
 
The format is based on [Keep a Changelog](http://keepachangelog.com/).
 
## NOTICE

Any change to the `scripts/` directory should be accompanied by version increases in the `docker/` directory! If you are editing this file, please ensure these changes propagate!

## 2026 December

### Changed

- **Breaking:** `data_structures/get_read_groups.py` now requires a `--dangerous-characters` argument and fails if any read group contains one of those characters, or spaces in `ID` or `SM`, unless `--permit-dangerous-characters` is given

## 2026 February

### Added

- Added `list-sex-probes.R` to dump the list of probes that align to the sex chromosomes [#283](https://github.com/stjudecloud/workflows/pull/283)

### Changed

- `filter.py` now accepts an optional set of files listing probes to exclude [#283](https://github.com/stjudecloud/workflows/pull/283)
- `methylation-preprocess.R` now outputs non-genomic probes, SNP affected probes, and non-SNP affected probes [#283](https://github.com/stjudecloud/workflows/pull/283)

## 2025 September

### Added

- Added `data_structures/get_read_groups.py` [#266](https://github.com/stjudecloud/workflows/pull/266)
- Added `htseq/calc_tpm.py` [#266](https://github.com/stjudecloud/workflows/pull/266)
- Added `detectionP` method from `minfi` to `methylation-preprocess.R` [#262](https://github.com/stjudecloud/workflows/pull/262)
- Added filtering step to `methylation/filter.py` to use probe p-values to filter low quality probes across a cohort [#262](https://github.com/stjudecloud/workflows/pull/262)

### Changed

- `util/calc_gene_lengths.py` renamed to `util/calc_feature_lengths.py` [#269](https://github.com/stjudecloud/workflows/pull/269)
- `methylation/combine.py` now has multiple strategies for merging [#262](https://github.com/stjudecloud/workflows/pull/262)

## 2025 August

### Changed

- Replaced `black` and `pyright` with `ruff` [#255](https://github.com/stjudecloud/workflows/pull/255).
- Beta value matrix now retains sample names as column names [#259](https://github.com/stjudecloud/workflows/pull/259)

## 2025 July

### Added

- Added `util/check_FQs_and_RGs.py` script [#235](https://github.com/stjudecloud/workflows/pull/235).
    - This script is a refactor of `star/sort_star_input.py` which is generalized for cases other than STAR.

### Changed

- `util/check_FQs_and_RGs.py` script now expects either space delimited _or_ tab escape sequence (`\t`) delimited read groups[#247](https://github.com/stjudecloud/workflows/pull/247).

### Removed

- Removed `star/sort_star_input.py` [#235](https://github.com/stjudecloud/workflows/pull/235).
    - As a consequence, the custom STAR docker image is no more.

## 2025 February

### Added

- Added `calc_global_phred_scores.py` and `calc_gene_lengths.py` scripts [#216](https://github.com/stjudecloud/workflows/pull/216).

## 2025 January

### Added

- Added `black` formatting and `pyright` validation for Python scripts [#201](https://github.com/stjudecloud/workflows/pull/201).

### Fixed

- Fixed processing of STAR inputs [#202](https://github.com/stjudecloud/workflows/pull/202).
- _Actually_ fixed processing of STAR inputs [#205](https://github.com/stjudecloud/workflows/pull/205).
