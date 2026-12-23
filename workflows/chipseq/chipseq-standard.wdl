version 1.3

import "../../data_structures/read_group.wdl"
import "../../tools/deeptools.wdl"
import "../../tools/fastp.wdl" as fp
import "../../tools/md5sum.wdl"
import "../../tools/picard.wdl"
import "../../tools/samtools.wdl"
import "../../tools/util.wdl"
import "../general/bam-to-fastqs.wdl" as b2fq
import "https://raw.githubusercontent.com/stjude/seaseq/2.3/workflows/workflows/mapping.wdl"
    as seaseq_map
import "https://raw.githubusercontent.com/stjude/seaseq/3.0/workflows/tasks/samtools.wdl"
    as seaseq_samtools
import "https://raw.githubusercontent.com/stjude/seaseq/3.0/workflows/tasks/seaseq_util.wdl"
    as seaseq_util

workflow chipseq_standard_experimental {
    meta {
        name: "ChIP-Seq Standard (Experimental)"
        description: "Runs the BWA ChIP-Seq alignment workflow for St. Jude Cloud."
        category: "Harmonization"
        outputs: {
            harmonized_bam: "A harmonized BWA aligned ChIP-Seq BAM file",
            bam_checksum: "STDOUT of the `md5sum` command run on the input BAM that has been redirected to a file",
            bam_index: "BAI index file associated with `harmonized_bam`",
            bigwig: "BigWig format coverage file",
            fastp_reports: "An array of `fastp` reports (in HTML format) corresponding to each read group",
            fastp_jsons: "An array of `fastp` reports (in JSON format) corresponding to each read group",
        }
        allowNestedInputs: true
    }

    parameter_meta {
        bam: "Input BAM format file to realign with bowtie"
        #@ except: DescriptionLength
        bowtie_indexes: "Database of v1 reference files for the bowtie aligner. Can be generated with https://github.com/stjude/seaseq/blob/master/workflows/tasks/bowtie.wdl."
        excludelist: "Optional list of regions that will be excluded after reference alignment"
        prefix: "Prefix for output files"
        enable_read_trimming: "Enable read trimming with `fastp`?"
        validate_input: "Run Picard ValidateSamFile on the input BAM?"
        use_all_cores: "Use all cores for multi-core steps?"
        subsample_n_reads: "Only process a random sampling of `n` reads. <=`0` for processing entire input BAM."
    }

    input {
        File bam
        Array[File]+ bowtie_indexes
        File? excludelist
        String prefix = basename(bam, ".bam")
        Boolean enable_read_trimming = false
        Boolean validate_input = true
        Boolean use_all_cores = false
        Int subsample_n_reads = -1
    }

    if (validate_input) {
        call picard.validate_bam as validate_input_bam {
            bam,
        }
    }

    if (subsample_n_reads > 0) {
        call samtools.subsample after validate_input_bam {
            bam,
            desired_reads = subsample_n_reads,
            use_all_cores,
        }
    }
    File selected_bam = select_first([subsample.sampled_bam, bam])

    call read_group.get_read_groups after validate_input_bam {
        bam = selected_bam,
    }

    call b2fq.bam_to_fastqs after validate_input_bam {
        bam = selected_bam,
        paired_end = false,
        concatenate = false,  # each read group's FASTQ is aligned separately
        use_all_cores,
    }

    # Pair each FASTQ with its read group by ID. The FASTQs are named
    # `<BAM name>.<read group ID>.fastq.gz`, but their order is set by a glob,
    # which needn't match the order of `get_read_groups`.
    String split_prefix = basename(selected_bam, ".bam")
    scatter (fastq in bam_to_fastqs.read1s) {
        scatter (rg in get_read_groups.read_groups) {
            if (basename(fastq) == "~{split_prefix}.~{rg.ID}.fastq.gz") {
                ReadGroup matching_read_group = rg
            }
        }
        # Fails if no read group matches the FASTQ
        Pair[File, ReadGroup] fastq_and_read_group = (fastq, select_first(
            matching_read_group
        ))

        if (enable_read_trimming) {
            call fp.fastp as trim {
                read_one_fastq = fastq_and_read_group.left,
                output_fastq = enable_read_trimming,
            }
        }
        if (!enable_read_trimming) {
            call fp.fastp {
                read_one_fastq = fastq_and_read_group.left,
                output_fastq = enable_read_trimming,
            }
        }

        File chosen_fastq = select_first([
            trim.single_end_reads_fastq_gz,
            fastq_and_read_group.left,
        ])

        call seaseq_util.basicfastqstats as basic_stats {
            fastqfile = chosen_fastq,
        }
        call seaseq_map.mapping as bowtie_single_end_mapping {
            fastqfile = chosen_fastq,
            index_files = bowtie_indexes,
            metricsfile = basic_stats.metrics_out,
            blacklist = excludelist,
        }
        File chosen_bam = select_first([
            bowtie_single_end_mapping.bklist_bam,
            bowtie_single_end_mapping.mkdup_bam,
            bowtie_single_end_mapping.sorted_bam,
        ])

        call read_group.read_group_to_string {
            read_group = fastq_and_read_group.right,
            format_as_sam_record = true,
        }
        call util.add_to_bam_header {
            bam = chosen_bam,
            additional_header = select_first([read_group_to_string.validated_read_group]),
        }
        call samtools.addreplacerg {
            bam = add_to_bam_header.reheadered_bam,
            read_group_id = fastq_and_read_group.right.ID,
        }
    }

    Array[File] aligned_bams = addreplacerg.tagged_bam
    scatter (aligned_bam in aligned_bams) {
        call picard.clean_sam as picard_clean {
            bam = aligned_bam,
        }
    }

    call picard.merge_sam_files as picard_merge {
        bams = picard_clean.cleaned_bam,
        prefix,
    }

    call seaseq_samtools.markdup {
        bamfile = picard_merge.merged_bam,
        outputfile = prefix + ".bam",
    }
    call samtools.index as samtools_index {
        bam = markdup.mkdupbam,
        use_all_cores,
    }
    #@ except: UnusedCall
    call picard.validate_bam {
        bam = markdup.mkdupbam,
    }

    call md5sum.compute_checksum {
        file = markdup.mkdupbam,
    }

    call deeptools.bam_coverage as deeptools_bam_coverage {
        bam = markdup.mkdupbam,
        bam_index = samtools_index.bam_index,
        prefix,
    }

    output {
        File harmonized_bam = markdup.mkdupbam
        File bam_checksum = compute_checksum.md5sum
        File bam_index = samtools_index.bam_index
        File bigwig = deeptools_bam_coverage.bigwig
        Array[File] fastp_reports = select_all(flatten([fastp.report, trim.report]))
        Array[File] fastp_jsons = select_all(flatten([fastp.report_json, trim.report_json]
        ))
    }
}
