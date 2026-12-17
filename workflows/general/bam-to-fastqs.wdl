version 1.4

import "../../tools/fq/fq.wdl"
import "../../tools/samtools/samtools.wdl"
import "../../tools/util/util.wdl"

workflow bam_to_fastqs {
    meta {
        name: "BAM to FASTQs"
        description: "Converts an input BAM file to one or more FASTQ files, performing QC checks along the way"
        category: "Utility"
        outputs: {
            read1s: {
                description: "Array of FASTQ files corresponding to either `first` reads (if `paired_end = true`) or all reads (if `paired_end = false`)",
                help: "If `concatenate = true`, contains a single FASTQ file.",
            },
            read2s: {
                description: "Array of FASTQ files corresponding to `last` reads (if `paired_end = true`)",
                help: "If `concatenate = true`, contains a single FASTQ file (undefined if `paired_end = false`).",
            },
        }
        allowNestedInputs: true
    }

    parameter_meta {
        bam: "BAM file to split into FASTQs"
        prefix: {
            description: "Prefix for the concatenated FASTQ files. Only used if `concatenate = true`.",
            help: "The extensions `.R1.fastq.gz` and `.R2.fastq.gz` (if `paired_end = true`) or `.fastq.gz` (if `paired_end = false`) will be added.",
        }
        concatenate: "Concatenate the per-read-group FASTQs into a single FASTQ (Single-End) or a single pair of FASTQs (Paired-End)?"
        paired_end: "Is the data Paired-End (true) or Single-End (false)?"
        use_all_cores: "Use all cores for multi-core steps?"
    }

    input {
        File bam
        String prefix = basename(bam, ".bam")
        Boolean concatenate = false
        Boolean paired_end = true
        Boolean use_all_cores = false
    }

    call samtools.quickcheck {
        bam,
    }

    call samtools.split after quickcheck {
        bam,
        use_all_cores,
    }
    scatter (split_bam in split.split_bams) {
        call samtools.bam_to_fastq {
            bam = split_bam,
            paired_end,
            use_all_cores,
        }
    }

    if (paired_end) {
        scatter (reads in zip(bam_to_fastq.read_one_fastq_gz, bam_to_fastq.read_two_fastq_gz
        )) {
            call fq.fqlint {
                read_one_fastq = select_first([reads.left, "undefined"]),
                read_two_fastq = reads.right,
            }
        }
    }
    if (!paired_end) {
        scatter (fq in bam_to_fastq.single_end_reads_fastq_gz) {
            call fq.fqlint as se_fqlint {
                read_one_fastq = select_first([fq, "undefined"]),
            }
        }
    }

    Array[File] split_read1s = if paired_end
        then select_all(bam_to_fastq.read_one_fastq_gz)
        else select_all(bam_to_fastq.single_end_reads_fastq_gz)
    Array[File?] split_read2s = bam_to_fastq.read_two_fastq_gz

    if (concatenate) {
        call util.concatenate_fastqs as concatenate_read1s after fqlint after se_fqlint {
            fastqs = split_read1s,
            outfile_name = prefix + (if paired_end then ".R1.fastq.gz" else ".fastq.gz"),
        }
        if (paired_end) {
            call util.concatenate_fastqs as concatenate_read2s after fqlint {
                fastqs = select_all(split_read2s),
                outfile_name = prefix + ".R2.fastq.gz",
            }
        }
    }

    output {
        Array[File] read1s = if concatenate
            then select_all([
                concatenate_read1s.concatenated_fastq,
            ])
            else split_read1s
        Array[File?] read2s = if concatenate
            then [concatenate_read2s.concatenated_fastq]
            else split_read2s
    }
}
