version 1.3

import "../../tools/fq.wdl"
import "../../tools/sra.wdl"
import "../../tools/util.wdl"

workflow sra_to_fastqs {
    meta {
        name: "SRA to FASTQs"
        description: "Downloads one or more SRA runs and converts them to gzipped FASTQs, optionally concatenating them and dumping aligned runs to BAM"
        help: "Each run's metadata is retrieved first, so disks are sized from the remote file size and mixed Paired-End and Single-End runs are flagged with a warning before downloading when `concatenate = true`. The layout of the FASTQs actually written decides whether concatenation proceeds."
        category: "Utility"
        outputs: {
            read1s: "Array of FASTQ files corresponding to either 1st reads (Paired-End runs) or all reads (Single-End runs)",
            read2s: "Array of FASTQ files corresponding to 2nd reads (Paired-End runs)",
            singletons: "Array of FASTQ files containing reads of Paired-End runs whose mate is missing. Never concatenated.",
            bams: "Array of coordinate-sorted BAMs, one per aligned run. Only generated if `dump_bam = true`.",
            bam_indexes: "Array of BAM index files corresponding to `bams`",
            metadata: "Array of `vdb-dump --info` reports, one per run",
        }
        allowNestedInputs: true
    }

    parameter_meta {
        accessions: "SRA run accessions to download (e.g. all runs of one sample)"
        ngc: "dbGaP repository key (`.ngc` file). Required for controlled-access runs."
        prefix: {
            description: "Prefix for the concatenated FASTQ files. Only used if `concatenate = true`.",
            help: "The extensions `.R1.fastq.gz` and `.R2.fastq.gz` (Paired-End) or `.fastq.gz` (Single-End) will be added.",
        }
        concatenate: "Concatenate the per-run FASTQs into a single FASTQ (Single-End) or a single pair of FASTQs (Paired-End)?"
        dump_bam: {
            description: "Also dump aligned runs to BAM?",
            help: "Aligned runs are downloaded once with `prefetch`, then converted to both FASTQs and a BAM. Unaligned runs only produce FASTQs.",
        }
        use_all_cores: "Use all cores for multi-core steps?"
    }

    input {
        Array[String]+ accessions
        File? ngc
        String prefix = accessions[0]
        Boolean concatenate = false
        Boolean dump_bam = false
        Boolean use_all_cores = false
    }

    scatter (accession in accessions) {
        call sra.sra_metadata {
            accession,
            ngc,
        }
    }

    # Advisory only: `sra_metadata.paired_end` is false when `READ_TYPE` is
    # unreadable, so a mismatch here may not be real
    call parse_input as check_metadata_layouts {
        paired_end = sra_metadata.paired_end,
        concatenate,
        warn_only = true,
    }

    scatter (i in range(length(accessions))) {
        Boolean bam_wanted = dump_bam && sra_metadata.aligned[i]

        if (!bam_wanted) {
            call sra.download_fastq {
                accession = accessions[i],
                sra_size_gb = sra_metadata.sra_size_gb[i],
                ngc,
                use_all_cores,
            }
        }

        if (bam_wanted) {
            call sra.prefetch {
                accession = accessions[i],
                sra_size_gb = sra_metadata.sra_size_gb[i],
                ngc,
            }
            call sra.fasterq_dump {
                sra = prefetch.sra,
                ngc,
                prefix = accessions[i],
                use_all_cores,
            }
            call sra.sam_dump {
                sra = prefetch.sra,
                ngc,
                prefix = accessions[i],
                use_all_cores,
            }
        }

        Array[File] read_one_candidates = select_all([
            download_fastq.read_one_fastq_gz,
            fasterq_dump.read_one_fastq_gz,
            download_fastq.single_end_reads_fastq_gz,
            fasterq_dump.single_end_reads_fastq_gz,
        ])
        File read_one = read_one_candidates[0]
        File? read_two = if defined(download_fastq.read_two_fastq_gz)
            then download_fastq.read_two_fastq_gz
            else fasterq_dump.read_two_fastq_gz
        File? singleton = if defined(download_fastq.singleton_reads_fastq_gz)
            then download_fastq.singleton_reads_fastq_gz
            else fasterq_dump.singleton_reads_fastq_gz

        Boolean output_paired_end = defined(read_two)

        call fq.fqlint {
            read_one_fastq = read_one,
            read_two_fastq = read_two,
        }
    }

    # The metadata layout can be wrong (e.g. unreadable `READ_TYPE`), so check
    # the layout of the FASTQs that were actually written before concatenating
    call parse_input as check_output_layouts {
        paired_end = output_paired_end,
        concatenate,
    }

    Boolean paired_end = output_paired_end[0]

    if (concatenate) {
        call util.concatenate_fastqs as concatenate_read1s after fqlint after check_output_layouts {
            fastqs = read_one,
            outfile_name = prefix + (if paired_end then ".R1.fastq.gz" else ".fastq.gz"),
        }
        if (paired_end) {
            call util.concatenate_fastqs as concatenate_read2s after fqlint after check_output_layouts {
                fastqs = select_all(read_two),
                outfile_name = prefix + ".R2.fastq.gz",
            }
        }
    }

    output {
        Array[File] read1s = if concatenate
            then select_all([
                concatenate_read1s.concatenated_fastq,
            ])
            else read_one
        Array[File?] read2s = if concatenate
            then [concatenate_read2s.concatenated_fastq]
            else read_two
        Array[File?] singletons = singleton
        Array[File?] bams = sam_dump.bam
        Array[File?] bam_indexes = sam_dump.bam_index
        Array[File] metadata = sra_metadata.info
    }
}

#@ except: EmptyOutputs
task parse_input {
    meta {
        description: "Validates the `sra_to_fastqs` workflow's provided inputs and the layout of its runs"
    }

    parameter_meta {
        paired_end: "Is each run Paired-End (true) or Single-End (false)? From `sra_metadata`, or from the FASTQs written."
        concatenate: "Will the per-run FASTQs be concatenated? If so, every run must share the same layout."
        warn_only: "Print a warning instead of failing when the runs' layouts differ?"
    }

    input {
        Array[Boolean] paired_end
        Boolean concatenate
        Boolean warn_only = false
    }

    command <<<
        set -euo pipefail

        if ~{concatenate}; then
            n_layouts=$(printf '%s\n' ~{sep(" ", paired_end)} | sort -u | wc -l)
            if [ "$n_layouts" -gt 1 ]; then
                if ~{warn_only}; then
                    >&2 echo "WARNING: run metadata suggests a mix of Paired-End and Single-End runs"
                    >&2 echo "Paired-End status of each run: ~{sep(", ", paired_end)}"
                    >&2 echo "Concatenation is checked again against the FASTQs written"
                else
                    >&2 echo "Cannot concatenate a mix of Paired-End and Single-End runs"
                    >&2 echo "Paired-End status of each run: ~{sep(", ", paired_end)}"
                    exit 1
                fi
            fi
        fi
    >>>

    requirements {
        container: "ghcr.io/stjudecloud/util:3.0.4"
        maxRetries: 1
    }
}
