# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## Unreleased

### Added

- `dragmap.wdl` with `build_hash_table` and `align` tasks (DRAGMAP 1.3.0; new `ghcr.io/stjudecloud/dragmap` image)
- `compose_str_table` task in `gatk4.wdl`
- `calibrate_dragstr_model` task in `gatk4.wdl` (GATK CalibrateDragstrModel), which estimates a BAM's DRAGstr parameters from the `compose_str_table` output, with an optional `interval_list` (e.g. exome targets)
- `dragen_mode` and `dragstr_params` inputs on `gatk4.haplotype_caller` (`--dragen-mode`, `--dragstr-params-path`). In DRAGEN mode `stand_call_conf` is not passed, because DRAGEN mode sets its own calling threshold.
- `reheader` task in `samtools.wdl`, which strips a prefix from @SQ names (e.g. `GRCh38#0#` from vg giraffe's PanSN path names) and optionally replaces the @SQ lines with a sequence dictionary's, without touching the alignments. With `all_dictionary_contigs`, the header lists every contig of the dictionary (required by Strelka2), provided the BAM's contigs are the dictionary's first contigs in order.
- `ref_paths` and `ref_name` inputs on `vg.giraffe` (`--ref-paths`, `--ref-name`). Without them, SAM/BAM/CRAM output from a graph with several reference assemblies (e.g. HPRC graphs, with GRCh38 and CHM13) places each read on whichever reference path it lands on.
- `happy.wdl` (`hap_py`, `som_py`) and `truvari.wdl` (`bench`) for benchmarking variant calls
- `bcftools.wdl` with a `view` task (include/exclude expressions), used to drop `ALT=*` records before `truvari.bench` in `benchmark-variant-calls`
- `parabricks.wdl` with `fq2bam` and `deepvariant` tasks (NVIDIA Parabricks 4.8.0; GPU BWA-MEM with sorting and duplicate marking, and GPU DeepVariant)
- `alt_contigs` input on `bwamem2.align` (placed as `<index prefix>.alt` next to the index) and `minimap2.align` (`--alt`) for ALT-aware mapping to a full reference
- `merge_mutect_stats` (GATK MergeMutectStats) and `learn_read_orientation_model` (GATK LearnReadOrientationModel) tasks in `mutect2.wdl`, for scattered Mutect2 runs and read-orientation artifact filtering
- `intervals` input on `mutect2.mutect2` (`-L`; e.g. one part of a scattered interval list) and `orientation_priors` input on `mutect2.filter_mutect` (`--ob-priors`)
- `calling_regions_bed` and `calling_regions_index` inputs on `strelka.germline` and `strelka.somatic` (Strelka2 `--callRegions`, bgzipped and tabix-indexed BED). On GRCh38 with hs38d1 decoys, one batch of decoy contigs otherwise runs single-threaded for about a day.
- Single-end input on `parabricks.fq2bam`: `read_two_fastqs_gz` is now optional (default empty); without it each `read_one_fastqs_gz` file is aligned with `--in-se-fq`
- `copy_comments` input on `bwa.bwa_mem`, `bwamem2.align` and `parabricks.fq2bam` (BWA `-C`), to carry SAM tags written into FASTQ comments (e.g. Ultima's `tp` and `t0`) through realignment
- `reference_fasta`, `reference_fasta_index` and `tags_to_keep` inputs on `samtools.bam_to_fastq`, for CRAM input and for copying read tags into FASTQ comments (`samtools fastq -T`)

### Changed

- `mutect2.mutect2` now always writes F1R2 counts (`--f1r2-tar-gz`), exposed as the new `f1r2_tar_gz` output, so `learn_read_orientation_model` can use them.
- `bwamem2.align` now passes `-K 10000000` by default (new `chunk_size` input). Without `-K`, BWA-MEM2 sizes each batch as 10,000,000 bases per thread and estimates insert sizes per batch, so alignments depended on `ncpu`. Alignments now match across thread counts, but differ slightly from earlier runs.
- `bwa.bwa_mem` now passes `-K 10000000` by default (new `chunk_size` input), as `bwamem2.align` does, so its alignments no longer depend on `ncpu` and can be matched read by read with `parabricks.fq2bam`. Paired-end alignments differ slightly from earlier runs.
- `gatk4.haplotype_caller`: `dbSNP_vcf` and `dbSNP_vcf_index` are now optional. dbSNP only fills the ID column, and the DRAGEN-GATK recipe does not use it.
- `vg.giraffe` memory is now set by a `memory_gb` input, with a default of 80 GB instead of a fixed 60 GB. With the HPRC v2.1 GRCh38 graph, Giraffe peaked at 73 GB.

### Fixed

- `clair.clair3` Illumina full-alignment. In every upstream `hkubal/clair3` image (checked: v2.0.3, v2.0.6), `realigner.cpp` declares `free_memory` `static`, so the realigner library doesn't export it; each full-alignment chunk crashed with `No symbol free_memory found in library`, `run_clair3.sh` still exited 0, and the merged VCF lost about half its calls (HG003 chr20: recall 0.55 SNP / 0.49 indel). The task now uses a new `ghcr.io/stjudecloud/clair3` image (`docker/clair3`: `hkubal/clair3:v2.0.6` with the `static` removed and the realigner rebuilt), and fails if the full-alignment log reports a crashed chunk.
- `gatk4.haplotype_caller` no longer hardcodes a 6,000 MB initial Java heap (`-Xms6000m`). With `memory_gb` below 7 the maximum heap was smaller than the initial heap and the JVM would not start. The initial heap is now the smaller of 6 GB and the maximum heap.
- `minimap2.index` documents that its `alt_contigs` input has no effect: minimap2 does not store `--alt` in a saved `.mmi`, so ALT-aware mapping needs `minimap2.align`'s new `alt_contigs` input.
- `picard.create_sequence_dictionary` now writes the dictionary with `-O` into the task directory. It previously redirected stdout and let Picard write the `.dict` next to the input FASTA, which fails on read-only input mounts and otherwise yields an empty output.

## 2026 November

### Added

- New `concatenate_fastqs` task in `util.wdl` for concatenating gzipped or uncompressed FASTQs

### Changed

- Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)

## 2026 September

### Added

- Added WDL implementation for Salmon (`index` and `quant` tasks) [#326](https://github.com/stjudecloud/workflows/pull/326)
- New `bwamem2.wdl` tool wrapper for the BWA-MEM2 aligner [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `clair.wdl` tool wrapper for the Clair3 variant caller [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `deepvariant.wdl` tool wrapper for Google DeepVariant [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `manta.wdl` tool wrapper for the Manta structural variant caller [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `minimap2.wdl` tool wrapper for minimap2 [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `mutect2.wdl` tool wrapper for the GATK Mutect2 somatic variant calling workflow [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `ngsep.wdl` tool wrapper for NGSEP germline variant calling [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `strelka.wdl` tool wrapper for the Strelka2 germline and somatic variant callers [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `vg.wdl` tool wrapper for the `vg` variant graph aligner [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `gatk4` tasks `apply_vqsr`, `variant_recalibrator`, `calculate_genotype_posteriors`, `genotype_gvcfs`, and `resource_to_string`, plus `Resource` struct and `RefConfidence`/`VariantMode` enums [#282](https://github.com/stjudecloud/workflows/pull/282)
- New `samtools.calmd` and `samtools.sort` tasks [#282](https://github.com/stjudecloud/workflows/pull/282)

### Changed

- `picard.mark_duplicates` and `picard.sort` now use a task-local `tmp/` directory for Java temp files [#282](https://github.com/stjudecloud/workflows/pull/282)
- `arriba.arriba_extract_fusion_supporting_alignments` now localizes BAM and BAI into the task working directory before invocation [#282](https://github.com/stjudecloud/workflows/pull/282)

### Fixed

- `bwa.wdl` `bwa_aln`, `bwa_aln_pe`, and `bwa_mem` tasks now correctly scale the `samtools view` thread count with `ncpu` [#282](https://github.com/stjudecloud/workflows/pull/282)
- `samtools.wdl` tasks (`split`, `flagstat`, `index`, `subsample`, `filter`, `merge`, `addreplacerg`, `collate`, `bam_to_fastq`, `fixmate`, `position_sorted_fixmate`, `markdup`, `calmd`, `sort`) now correctly scale their thread count with `ncpu`; previously, a single-core allocation would trip `set -euo pipefail` and abort the task before doing any work [#282](https://github.com/stjudecloud/workflows/pull/282)
- `picard.create_sequence_dictionary` now correctly derives the default `outfile_name` for FASTA inputs with `.fasta`, `.fna`, or `.gz`-compressed extensions (previously only `.fa` was stripped, producing names like `genome.fa.gz.dict`) [#282](https://github.com/stjudecloud/workflows/pull/282)
- `kraken2.wdl` `kraken` task now exposes `confidence`, `minimum_hit_groups`, and `quick` parameters [#331](https://github.com/stjudecloud/workflows/pull/331)
- Documented previously unexposed/undocumented parameters in `star.wdl` (`outSAMtype`, `outMultimapperOrder`) and `qualimap.wdl` (`-p`) using a new `omitted_parameters` `meta` convention [#331](https://github.com/stjudecloud/workflows/pull/331)

## 2026 August

### Changed

- Enforced non-empty qualifiers on `Array[*]` types that cannot be empty [#328](https://github.com/stjudecloud/workflows/pull/328)

## 2026 February

### Changed

- gzip `picard.validate_bam` output when not in `summary_mode` [#298](https://github.com/stjudecloud/workflows/pull/298)
- Lowered default disk allocation for `picard.validate_bam` [#298](https://github.com/stjudecloud/workflows/pull/298)
- Converted size checks to GB from GiB [#302](https://github.com/stjudecloud/workflows/pull/302)

## 2026 January

### Changed

- Bumped `fastp` memory requirements [#284](https://github.com/stjudecloud/workflows/pull/284)

### Removed

- Removed the long deprecated and unused `estimate.wdl` tool [#292](https://github.com/stjudecloud/workflows/pull/292)

## 2025 December

### Changed

- `mark_duplicates` in `picard.wdl` had a memory constant used for small BAMs bumped from +6GB to +12GB [#279](https://github.com/stjudecloud/workflows/pull/279)

## 2025 October

### Fixed

- Prevented `ngsderive strandedness` from writing to read only file systems [#272](https://github.com/stjudecloud/workflows/pull/272)

## 2025 September

### Changed

- `calc_gene_lengths` in `util.wdl` was renamed to `calc_feature_lengths` [#269](https://github.com/stjudecloud/workflows/pull/269)
- `calc_tpm` task in `htseq.wdl` had the `gene_lengths` input renamed to `feature_lengths` [#269](https://github.com/stjudecloud/workflows/pull/269)
- Added `rm` statements to clean up temporary files at the end of `bwa` and `star` tasks [#268](https://github.com/stjudecloud/workflows/pull/268)
- Bumped `fq` versions from `0.11.0` to `0.12.0` [#261](https://github.com/stjudecloud/workflows/pull/261).
- Ported the python heredoc used in `htseq.calc_tpm` to a full script [#266](https://github.com/stjudecloud/workflows/pull/266)
- Updated to the latest MultiQC (v1.31) which stabilized the `.parquet` output format file [#264](https://github.com/stjudecloud/workflows/pull/264).

## 2025 August

### Changed

- `util.split_string` now requires an explicitly provided `delimiter` input (instead of defaulting to `" , "`) [#260](https://github.com/stjudecloud/workflows/pull/260).
- Scaled back `bwa.bwa_aln_pe` disk usage by 5gb [#260](https://github.com/stjudecloud/workflows/pull/260).
- Updated to the latest version of MultiQC (v1.30) and made some API changes in the process [#258](https://github.com/stjudecloud/workflows/pull/258).

### Fixed

- Upstream bug in Sprocket patched locally [#251](https://github.com/stjudecloud/workflows/pull/251)
  - Upstream bug [here](https://github.com/stjude-rust-labs/wdl/issues/574)
  - Local fix was moving a private declaration in `samtools.merge_sam_files` to the command body

### Removed

- Removed `util.qc_summary` which has been out of date from `quality-check-standard` for a very long time [#251](https://github.com/stjudecloud/workflows/pull/251)

## 2025 July

### Added

- Added `util.check_fastq_and_rg_concordance` task for alignment pre-processing [#235](https://github.com/stjudecloud/workflows/pull/235).
- Added `fastp` task for FASTQ QC and read trimming [#244](https://github.com/stjudecloud/workflows/pull/244).

### Changed

- `util.check_fastq_and_rg_concordance` task no longer accepts tab literal delimiters. Use `\t` instead [#247](https://github.com/stjudecloud/workflows/pull/247).
- `bwa` alignment tasks now require the `read_group` argument [#244](https://github.com/stjudecloud/workflows/pull/244).
- "validation tasks" no longer have output sections [#240](https://github.com/stjudecloud/workflows/pull/240).
- "lightweight tasks" now rely on the WDL spec's default `memory` and `disks` values instead of manually specifying something arbitrary [#240](https://github.com/stjudecloud/workflows/pull/240).
- `star.alignment` now specifies `read_one_fastqs_gz` and `read_groups` must be non-empty [#235](https://github.com/stjudecloud/workflows/pull/235).
  - immediately reverted in [#240](https://github.com/stjudecloud/workflows/pull/240).
- `star.alignment` input `read_two_fastqs_gz` is now an `Array[File]+?`, allowing it to be omitted entirely [#235](https://github.com/stjudecloud/workflows/pull/235).
  - immediately reverted in [#240](https://github.com/stjudecloud/workflows/pull/240).

### Removed

- removed interleaved FASTQ option from `samtools.bam_to_fastq` [#244](https://github.com/stjudecloud/workflows/pull/244).
- removed all uses of non-empty (`+`) array qualifier [#240](https://github.com/stjudecloud/workflows/pull/240).
- `star.alignment` no longer sorts inputs prior to passing to STAR [#235](https://github.com/stjudecloud/workflows/pull/235).
  - This means you have to ensure the FASTQs and RG records are concordant in your inputs!
- `util.get_read_groups` has been removed [#235](https://github.com/stjudecloud/workflows/pull/235).
  - see `data_structures/read_group.wdl` for an alternative.

## 2025 May

### Fixed

- Replace an object to struct coercion in `samtools.wdl` with the proper struct type [#227](https://github.com/stjudecloud/workflows/pull/227).

## 2025 February

## Added

- Added a default `prefix` calculation for `star.alignment` [#220](https://github.com/stjudecloud/workflows/pull/220).

### Changed

- `ngsderive.encoding` removed the `String inferred_encoding` output [#216](https://github.com/stjudecloud/workflows/pull/216).
- Improved the REGEX used to calculate a prefix for FASTQ input files in various tools [#220](https://github.com/stjudecloud/workflows/pull/220).

## 2025 January

### Changed

- `util.get_read_groups` had the param `format_for_star` reworked to a more generic `clean` parameter [#205](https://github.com/stjudecloud/workflows/pull/205).
- `star.alignment` now takes an `Array[String]` for `read_groups` instead of a single `String` [#205](https://github.com/stjudecloud/workflows/pull/205).
