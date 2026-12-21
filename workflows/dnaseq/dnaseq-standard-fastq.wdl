## **WARNING:** this workflow is experimental! Use at your own risk!
version 1.3

import "../../data_structures/read_group.wdl"
import "../../tools/fq.wdl"
import "./dnaseq-core.wdl" as dnaseq_core_wf
import "./dnaseq-standard.wdl" as dnaseq_standard

workflow dnaseq_standard_fastq_experimental {
    meta {
        name: "DNA-Seq Standard (Experimental, FASTQ)"
        description: "Aligns DNA reads using bwa"
        category: "Harmonization"
        outputs: {
            harmonized_bam: "Harmonized DNA-Seq BAM, aligned with bwa",
            harmonized_bam_index: "Index for the harmonized DNA-Seq BAM file",
            fastp_reports: "An array of `fastp` reports (in HTML format) corresponding to each read group",
            fastp_jsons: "An array of `fastp` reports (in JSON format) corresponding to each read group",
        }
        allowNestedInputs: true
    }

    parameter_meta {
        bwa_db: "Gzipped tar archive of the bwa reference files. Files should be at the root of the archive."
        read_one_fastqs_gz: "Input gzipped FASTQ format file(s) with 1st read in pair to align"
        read_two_fastqs_gz: "Input gzipped FASTQ format file(s) with 2nd read in pair to align"
        read_groups: {
            description: "An Array of structs defining read groups to include in the harmonized BAM. Must correspond to input FASTQs. ",
            warning: "Each read group ID must be contained in the basename of a pair of FASTQ files. This requirement means the length of `read_groups` must equal the length of `read_one_fastqs_gz` and the length of `read_two_fastqs_gz`. Only the `ID` field is required, and it must be unique for each read group defined. See data_structures/read_group.wdl for help formatting your input JSON.",
            external_help: "https://samtools.github.io/hts-specs/SAMv1.pdf",
        }
        prefix: {
            description: "Prefix for the BAM file. The extension `.bam` will be added.",
            help: "See `../../README.md` for more information on the default prefix evaluation.",
            group: "Common",
        }
        aligner: {
            description: "BWA aligner to use",
            choices: [
                "mem",
                "aln",
            ],
        }
        enable_read_trimming: "Enable read trimming with `fastp`?"
        validate_input: "Ensure input FASTQs ares well-formed before beginning harmonization?"
        use_all_cores: "Use all cores? Recommended for cloud environments."
        reads_per_file: "Controls the number of reads per FASTQ file for internal split to run BWA in parallel."
        subsample_n_reads: "Only process a random sampling of `n` reads. Any `n`<=`0` for processing entire input."
    }

    input {
        File bwa_db
        Array[File]+ read_one_fastqs_gz
        Array[File] read_two_fastqs_gz
        Array[ReadGroup]+ read_groups
        String prefix = sub(basename(read_one_fastqs_gz[0]), "(([_.][rR](?:ead)?[12])((?:[_.-][^_.-]*?)*?))?\\.(fastq|fq)(\\.gz)?$",
            ""  # Once replacing with capturing groups is supported, replace with group 3
        )
        String aligner = "mem"
        Boolean enable_read_trimming = false
        Boolean validate_input = true
        Boolean use_all_cores = false
        Int reads_per_file = 10000000
        Int subsample_n_reads = -1
    }

    call dnaseq_standard.parse_input {
        aligner,
    }

    scatter (rg in read_groups) {
        call read_group.read_group_to_string after parse_input {
            read_group = rg,
            format_as_sam_record = true,
        }
    }

    if (validate_input) {
        scatter (reads in zip(read_one_fastqs_gz, read_two_fastqs_gz)) {
            call fq.fqlint after read_group_to_string {
                read_one_fastq = reads.left,
                read_two_fastq = reads.right,
            }
        }
    }

    if (subsample_n_reads > 0) {
        Int reads_per_pair = ceil(subsample_n_reads / length(read_one_fastqs_gz))
        scatter (reads in zip(read_one_fastqs_gz, read_two_fastqs_gz)) {
            call fq.subsample after fqlint {
                read_one_fastq = reads.left,
                read_two_fastq = reads.right,
                record_count = reads_per_pair,
                # Keep the whole FASTQ name, so read group IDs that follow the
                # read number (e.g. `S_R1_RG1.fastq.gz`) stay in the output names
                prefix = sub(basename(reads.left), "\\.(fastq|fq)(\\.gz)?$", ""),
            }
        }
    }
    Array[File] selected_read_one_fastqs = select_first([
        subsample.subsampled_read1,
        read_one_fastqs_gz,
    ])
    Array[File] selected_read_two_fastqs = select_all(select_first([
        subsample.subsampled_read2,
        read_two_fastqs_gz,
    ]))

    call dnaseq_core_wf.dnaseq_core_experimental after fqlint {
        read_one_fastqs_gz = selected_read_one_fastqs,
        read_two_fastqs_gz = selected_read_two_fastqs,
        bwa_db,
        read_groups = select_all(read_group_to_string.validated_read_group),
        prefix,
        aligner,
        enable_read_trimming,
        reads_per_file,
        use_all_cores,
    }

    output {
        File harmonized_bam = dnaseq_core_experimental.harmonized_bam
        File harmonized_bam_index = dnaseq_core_experimental.harmonized_bam_index
        Array[File] fastp_reports = dnaseq_core_experimental.fastp_reports
        Array[File] fastp_jsons = dnaseq_core_experimental.fastp_jsons
    }
}
