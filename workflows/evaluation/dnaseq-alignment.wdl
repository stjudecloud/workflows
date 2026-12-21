version 1.3

import "../../data_structures/read_group.wdl" as read_group_ds
import "../../tools/bwa.wdl" as bwa
import "../../tools/bwamem2.wdl" as bwamem2
import "../../tools/dragmap.wdl" as dragmap
import "../../tools/minimap2.wdl" as minimap2
import "../../tools/samtools.wdl" as samtools
import "../../tools/vg.wdl" as vg
import "../general/alignment-post.wdl" as alignment_post

workflow align {
    meta {
        name: "Aligner comparison workflow"
        description: "Align sequencing reads to a reference genome with a variety of aligners"
        category: "Utility"
        outputs: {
            bwamem2_bam: "BAM file output from BWA-MEM2 alignment",
            bwamem2_bam_index: "BAM index file for BWA-MEM2 alignments",
            vg_giraffe_bam: "BAM file output from vg giraffe alignment",
            vg_giraffe_bam_index: "BAM index file for vg giraffe alignments",
            minimap2_bam: "BAM file output from minimap2 alignment",
            minimap2_bam_index: "BAM index file for minimap2 alignments",
            bwa_bam: "BAM file output from BWA alignment",
            bwa_bam_index: "BAM index file for BWA alignments",
            dragmap_bam: "BAM file output from DRAGMAP alignment",
            dragmap_bam_index: "BAM index file for DRAGMAP alignments",
        }
        allowNestedInputs: true
    }

    parameter_meta {
        read_one_fastq_gz: "Input gzipped FASTQ read one file to align"
        reference_fasta: "Reference genome in FASTA format"
        read_group: "The read group to be included in the SAM header"
        read_two_fastq_gz: "Input gzipped FASTQ read two file to align (for paired-end data)"
        bwamem2_reference: "The BWA-MEM2 index file for the reference genome"
        giraffe_gbz_graph: "The vg GBZ graph file for the reference genome"
        giraffe_minimizer_index: "The vg minimizer index file for the reference genome"
        giraffe_zipcode_name: "The vg zipcode name file for the reference genome"
        giraffe_distance_index: "The vg distance index file for the reference genome"
        giraffe_ref_paths: {
            description: "Optional ordered list of graph paths for vg giraffe's BAM output",
            help: "Needed for graphs with more than one reference assembly (e.g. HPRC graphs, which carry GRCh38 and CHM13). List the reference's paths (e.g. `GRCh38#0#chr1`) in the order of `reference_fasta`.",
        }
        minimap2_reference: "The minimap2 index file for the reference genome"
        bwamem_reference: "The BWA index tar.gz file for the reference genome"
        dragmap_hash_table: "The DRAGMAP hash table tar.gz file for the reference genome. Required when `run_dragmap` is true."
        reference_dict: {
            description: "Optional sequence dictionary of `reference_fasta`",
            help: "If provided, vg giraffe's BAM header is rewritten to list every contig of this dictionary, with its @SQ lines (checksums describe `reference_fasta`, and tools such as Strelka2 that require every reference contig accept the BAM). The graph's reference paths, after `giraffe_contig_prefix` is stripped, must be the dictionary's first contigs in the same order (see `giraffe_ref_paths`).",
        }
        giraffe_contig_prefix: "Optional prefix to strip from vg giraffe's @SQ names (e.g. `GRCh38#0#`) so they match `reference_fasta`"
        output_prefix: "Output file prefix for aligned reads"
        run_bwamem: "Whether to run BWA-MEM alignment"
        run_bwamem2: "Whether to run BWA-MEM2 alignment"
        run_giraffe: "Whether to run vg giraffe alignment"
        run_minimap2: "Whether to run minimap2 alignment"
        run_dragmap: "Whether to run DRAGMAP alignment"
        ncpu: "Number of threads to use for alignment"
        modify_disk_size_gb: "Additional disk space to allocate (in GB)"
    }

    input {
        File read_one_fastq_gz
        File reference_fasta
        ReadGroup read_group
        File? read_two_fastq_gz
        File? bwamem2_reference
        File? giraffe_gbz_graph
        File? giraffe_minimizer_index
        File? giraffe_zipcode_name
        File? giraffe_distance_index
        File? giraffe_ref_paths
        File? minimap2_reference
        File? bwamem_reference
        File? dragmap_hash_table
        File? reference_dict
        String? giraffe_contig_prefix
        String output_prefix = "aligned_output"
        Boolean run_bwamem = true
        Boolean run_bwamem2 = true
        Boolean run_giraffe = true
        Boolean run_minimap2 = true
        Boolean run_dragmap = false
        Int ncpu = 30
        Int modify_disk_size_gb = 0
    }

    call read_group_ds.read_group_to_string as read_group_string {
        read_group,
        format_as_sam_record = true,
    }

    if (run_bwamem2) {
        call bwamem2.align as bwamem2 {
            read_one_fastq_gz,
            read_two_fastq_gz,
            reference_index = select_first([bwamem2_reference]),
            prefix = "~{output_prefix}_bwamem2",
            ncpu,
            modify_disk_size_gb,
            read_group = select_first([read_group_string.validated_read_group]),
        }

        call alignment_post.alignment_post as bwamem2_post {
            bam = bwamem2.alignments,
            mark_duplicates = true,
        }
    }

    if (run_giraffe) {
        call vg.giraffe as vg_giraffe {
            read_one_fastq_gz,
            read_two_fastq_gz,
            gbz_graph = select_first([giraffe_gbz_graph]),
            minimizer_index = select_first([giraffe_minimizer_index]),
            zipcode_name = select_first([giraffe_zipcode_name]),
            distance_index = select_first([giraffe_distance_index]),
            ref_paths = giraffe_ref_paths,
            output_name = "~{output_prefix}_vg.bam",
            output_format = "BAM",
            ncpu,
            modify_disk_size_gb,
        }

        if (defined(giraffe_contig_prefix) || defined(reference_dict)) {
            call samtools.reheader as giraffe_reheader {
                bam = vg_giraffe.alignments,
                sequence_dictionary = reference_dict,
                contig_prefix = select_first([giraffe_contig_prefix, ""]),
                all_dictionary_contigs = defined(reference_dict),
            }
        }

        call read_group_ds.read_group_to_string as read_group_array_ws {
            read_group,
            split_on_field = true,
        }

        call samtools.addreplacerg {
            bam = select_first([giraffe_reheader.reheadered_bam, vg_giraffe.alignments]),
            orphan_only = false,
            read_group_line = select_first([
                read_group_array_ws.validated_read_group_array,
            ]),
        }
        call samtools.calmd {
            bam = addreplacerg.tagged_bam,
            reference_fasta,
        }

        call alignment_post.alignment_post as giraffe_post {
            bam = calmd.calmd_bam,
            mark_duplicates = true,
        }
    }

    if (run_minimap2) {
        call minimap2.align as minimap2 {
            read_one_fastq_gz,
            read_two_fastq_gz,
            reference_index = select_first([minimap2_reference]),
            output_name = "~{output_prefix}_minimap2.bam",
            ncpu,
            modify_disk_size_gb,
            read_group = select_first([read_group_string.validated_read_group]),
        }

        call alignment_post.alignment_post as minimap2_post {
            bam = minimap2.alignments,
            mark_duplicates = true,
        }
    }

    if (run_bwamem) {
        call bwa.bwa_mem as bwa_mem {
            read_one_fastq_gz,
            read_two_fastq_gz,
            bwa_db_tar_gz = select_first([bwamem_reference]),
            prefix = "~{output_prefix}_bwa",
            ncpu,
            modify_disk_size_gb,
            read_group = select_first([read_group_string.validated_read_group]),
        }

        call alignment_post.alignment_post as bwa_mem_post {
            bam = bwa_mem.bam,
            mark_duplicates = true,
        }
    }

    if (run_dragmap) {
        call dragmap.align as dragmap_align {
            read_one_fastq_gz,
            read_two_fastq_gz,
            hash_table_tar_gz = select_first([dragmap_hash_table]),
            prefix = "~{output_prefix}_dragmap",
            ncpu,
            modify_disk_size_gb,
            read_group = select_first([read_group_string.validated_read_group]),
        }

        call alignment_post.alignment_post as dragmap_post {
            bam = dragmap_align.alignments,
            mark_duplicates = true,
        }
    }

    output {
        File? bwamem2_bam = bwamem2_post.processed_bam
        File? bwamem2_bam_index = bwamem2_post.bam_index
        File? vg_giraffe_bam = giraffe_post.processed_bam
        File? vg_giraffe_bam_index = giraffe_post.bam_index
        File? minimap2_bam = minimap2_post.processed_bam
        File? minimap2_bam_index = minimap2_post.bam_index
        File? bwa_bam = bwa_mem_post.processed_bam
        File? bwa_bam_index = bwa_mem_post.bam_index
        File? dragmap_bam = dragmap_post.processed_bam
        File? dragmap_bam_index = dragmap_post.bam_index
    }
}
