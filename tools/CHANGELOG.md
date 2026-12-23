# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## 2026 December

### Fixed

- `gatk.split_n_cigar_reads` uses the correct FASTA path [#349](https://github.com/stjudecloud/workflows/pull/349)
- `gatk.base_recalibrator` allows non-gzipped dbSNP VCFs and documents the requirement `known_indels_sites_vcfs` must be Gzipped [#349](https://github.com/stjudecloud/workflows/pull/349)
- `picard.create_sequence_dictionary` uses the correct output [#349](https://github.com/stjudecloud/workflows/pull/349)
- `gatk4.base_recalibrator` now also keeps the real index extension for the known-indels VCFs, so `known_indels_sites_vcfs` no longer have to be gzipped [#347](https://github.com/stjudecloud/workflows/issues/347)
- `gatk4.apply_vqsr` now links the recalibration file's and the input VCF's indexes with their real extensions instead of `.tbi`
- VCF indexes keep their real extension (`.tbi`, `.csi` or `.idx`) and are linked next to their VCF in `gatk4` `haplotype_caller`, `variant_filtration`, `variant_recalibrator`, `calculate_genotype_posteriors` and `genotype_gvcfs`, and in `mutect2` `mutect2`, `filter_mutect` and `get_pileup_summaries`
- `gatk4.calculate_genotype_posteriors` keeps the supporting VCF's real name, so a plain `.vcf` works
- `picard.merge_vcfs` and `gatk4.merge_vcfs` link each input into its own folder (inputs with the same file name no longer fail with "File exists"), keep each index's real extension, check that the VCF and index counts match, and name the output index `.idx` for uncompressed output
- Somatic callers (`mutect2.mutect2`, `manta.manta_somatic`, `strelka.somatic`, `deepvariant.deepsomatic`, `clair.clair_s`) link tumor and normal BAMs into separate folders, so BAMs with the same file name no longer overwrite each other
- `mutect2.mutect2` links the germline resource and panel of normals whenever they are given, instead of only when their index is also given
- `picard.validate_bam` now fails on warnings when `deny_warnings` is true and `deny_errors` is false (shell operator precedence let them pass)
- `picard.clean_sam` and `picard.mark_duplicates` no longer fail on non-coordinate-sorted input, for which Picard writes no index
- `md5sum.compute_checksum` records only the file name, so `md5sum -c` works outside the container
- `samtools.bam_to_fastq` waits for `samtools collate`/`view` and fails if it did, instead of possibly writing truncated FASTQs
- `bwa.bwa_aln_pe` writes each `bwa aln` result to a file and checks both succeeded; process substitution hid failures
- `samtools` `collate`, `bam_to_fastq` and `position_sorted_fixmate`, and `sambamba` `sort` and `markdup`, write temporary files to the task's working directory instead of the container's `/tmp`
- `sambamba.markdup` log now captures sambamba's output (it logs to STDERR; the log was empty)
- `deepvariant.deepvariant` report outputs (`runtime_html`, `vcf_stats`) now point at the files DeepVariant writes
- `gatk4.mark_duplicates_spark` with `create_bam = false` writes and deletes a throwaway BAM instead of writing to `/dev/null`, which failed without root
- `mako.sort` only writes an index for coordinate-sorted output
- `util.add_to_bam_header` expands `\t` escapes, so SAM records from `read_group_to_string` with `format_as_sam_record` produce a valid header
- `util.split_string` matches the delimiter literally and no longer breaks on single quotes in the input
- `vg.index` no longer picks up the reference FASTA in its output when the FASTA name starts with `db_prefix`
- `qualimap.rnaseq` no longer passes empty arguments when `name_sorted` or `paired_end` is false
- A gzip failure while decompressing a reference FASTA, GTF or transcript FASTA now fails the task, instead of silently linking the compressed file (all tools that decompress these inputs)
- FASTA names that don't end in `.fa` or `.fasta` are no longer clipped by one character in `gatk4` and `mutect2`
- Disk for `bwa.build_bwa_db` and `bwamem2.index` is sized from the uncompressed genome; `bwamem2.index` ran out of disk for human references
- Memory for `arriba.arriba` accounts for the reference assembly

### Changed

- `mutect2.mutect2`: `normal_sample_name` and `tumor_sample_name` are now optional. If `normal_sample_name` is not given, it is read from the normal BAM; the old default (the BAM's file name) only worked when it matched the `SM` tag.
- `gatk4.genotype_gvcfs` output is now named `<prefix>.vcf.gz` (it was `<prefix>.g.vcf.gz`, but it is a genotyped VCF, not a gVCF)
- `picard.clean_sam`: `cleaned_bam_index` is now optional

### Deprecated

- `util.split_string` is deprecated in favor of the WDL 1.3 standard library function `split()`. Note that `split()` treats the delimiter as a regular expression.

### Security

- `mutect2.mutect2` sample names are no longer interpolated into the `command` section, preventing shell injection via crafted sample names (for example, `SM` values read from BAM headers)
- `util.split_string` no longer interpolates its inputs into the `command` section
- Read group strings are no longer interpolated into the `command` sections of `bwa.bwa_aln`, `bwa.bwa_aln_pe`, `bwa.bwa_mem`, `samtools.addreplacerg`, `star.alignment`, `util.add_to_bam_header`, and `util.check_fastq_and_rg_concordance`, preventing shell injection via crafted read group values
- The output file name and FASTQ paths are no longer interpolated into the `command` section of `util.concatenate_fastqs`, preventing shell injection via crafted file names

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
