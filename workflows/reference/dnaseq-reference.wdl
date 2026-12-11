version 1.3

import "../../tools/bwa.wdl"
import "../../tools/bwamem2.wdl"
import "../../tools/dragmap.wdl"
import "../../tools/gatk4.wdl"
import "../../tools/happy.wdl"
import "../../tools/minimap2.wdl"
import "../../tools/picard.wdl"
import "../../tools/samtools.wdl"
import "../../tools/util.wdl"
import "../../tools/vg.wdl"

workflow dnaseq_reference {
    meta {
        name: "DNA-Seq Reference Build"
        description: "Builds every DNA-Seq alignment and variant calling index from one checksum-verified reference FASTA"
        help: "All aligners, callers and benchmarks must use the identical FASTA; building everything from one checksum-verified download guarantees that. Use the GRCh38 no-alt analysis set (optionally with the hs38d1 decoys), not a full assembly with ALT or patch scaffolds, which produce MAPQ 0 in duplicated regions (e.g. MHC, KIR) for aligners that are not ALT-aware. The vg index built here is a linear (variant-free) graph unless `vg_vcf_files` are supplied via nested inputs; for pangenome mapping, use a prebuilt HPRC graph whose reference path matches this FASTA."
        category: "Reference"
        outputs: {
            reference_fa: "FASTA format reference file used to generate every other output",
            reference_fa_index: "samtools FASTA index (.fai) of the uncompressed reference",
            reference_dict: "Picard sequence dictionary (.dict) of the reference",
            bwa_db_tar_gz: "Gzipped tar archive of the BWA reference files",
            bwamem2_db_tar_gz: "Gzipped tar archive of the BWA-MEM2 reference files",
            minimap2_index: "minimap2 index (.mmi) built with the short-read (`sr`) minimizer settings",
            dragmap_hash_table_tar_gz: "Gzipped tar archive of the DRAGMAP hash table",
            str_table: "GATK STR table for DRAGEN-mode HaplotypeCaller (`CalibrateDragstrModel`)",
            vcfeval_template_tar_gz: "Gzipped tar archive of the RTG SDF used as the hap.py `vcfeval` template",
            vg_index: "vg autoindex output files for vg giraffe",
        }
        allowNestedInputs: true
    }

    parameter_meta {
        reference_fa_name: "Name of output reference FASTA file"
        reference_name: "Base name used for all index outputs, e.g. `GRCh38_no_alt_plus_hs38d1`"
        local_reference_fa: "Local reference FASTA (may be gzipped) to use instead of downloading `reference_fa_url`"
        dragmap_mask_bed: "Optional BED of regions to mask in the DRAGMAP hash table"
        reference_fa_url: "URL to retrieve the reference FASTA file from. Ignored if `local_reference_fa` is given."
        reference_fa_md5: "Expected md5sum of reference FASTA file"
        assembly_name: "Assembly name written to the sequence dictionary (`AS` tag)"
        species: "Species written to the sequence dictionary (`SP` tag)"
        build_bwa: "Build the BWA index?"
        build_bwamem2: "Build the BWA-MEM2 index?"
        build_minimap2: "Build the minimap2 index?"
        build_dragmap: "Build the DRAGMAP hash table?"
        build_str_table: "Build the GATK STR table for DRAGEN-mode HaplotypeCaller?"
        build_vcfeval_template: "Build the RTG SDF used by hap.py with `engine: vcfeval`?"
        build_vg: "Build a vg giraffe index with `vg autoindex`?"
        reference_fa_disk_size_gb: "Disk size in GB to allocate for the reference FASTA download"
    }

    input {
        String reference_fa_name
        String reference_name
        File? local_reference_fa
        File? dragmap_mask_bed
        String? reference_fa_url
        String? reference_fa_md5
        String assembly_name = "GRCh38"
        String species = "Homo sapiens"
        Boolean build_bwa = true
        Boolean build_bwamem2 = true
        Boolean build_minimap2 = true
        Boolean build_dragmap = true
        Boolean build_str_table = true
        Boolean build_vcfeval_template = true
        Boolean build_vg = false
        Int reference_fa_disk_size_gb = 10
    }

    if (!defined(local_reference_fa)) {
        call util.download as reference_download {
            url = select_first([reference_fa_url]),
            outfile_name = reference_fa_name,
            disk_size_gb = reference_fa_disk_size_gb,
            md5sum = reference_fa_md5,
        }
    }

    File fasta = select_first([local_reference_fa, reference_download.downloaded_file])

    call samtools.faidx {
        fasta,
    }

    call picard.create_sequence_dictionary {
        fasta,
        assembly_name,
        fasta_url = reference_fa_url,
        species,
    }

    if (build_bwa) {
        call bwa.build_bwa_db {
            reference_fasta = fasta,
            db_name = reference_name + ".bwa_db",
        }
    }

    if (build_bwamem2) {
        call bwamem2.index as bwamem2_index {
            reference_fasta = fasta,
            db_name = reference_name + ".bwamem2_db",
        }
    }

    if (build_minimap2) {
        call minimap2.index as minimap2_build {
            reference_fasta = fasta,
            index_name = reference_name + ".sr.mmi",
            # minimizer settings of the `sr` preset; fixed at index build time
            minimizer_kmer_size = 21,
            minimizer_window_size = 11,
        }
    }

    if (build_dragmap) {
        call dragmap.build_hash_table {
            reference_fasta = fasta,
            mask_bed = dragmap_mask_bed,
            db_name = reference_name + ".dragmap",
        }
    }

    if (build_str_table) {
        call gatk4.compose_str_table {
            fasta,
            fasta_index = faidx.fasta_index,
            dict = create_sequence_dictionary.dictionary,
            outfile_name = reference_name + ".str_table.zip",
        }
    }

    if (build_vcfeval_template) {
        call happy.build_vcfeval_template as vcfeval_template {
            reference_fasta = fasta,
            sdf_name = reference_name + ".sdf",
        }
    }

    if (build_vg) {
        call vg.index as vg_build {
            reference_fasta = fasta,
            db_prefix = reference_name,
        }
    }

    output {
        File reference_fa = fasta
        File reference_fa_index = faidx.fasta_index
        File reference_dict = create_sequence_dictionary.dictionary
        File? bwa_db_tar_gz = build_bwa_db.bwa_db_tar_gz
        File? bwamem2_db_tar_gz = bwamem2_index.reference_index
        File? minimap2_index = minimap2_build.reference_index
        File? dragmap_hash_table_tar_gz = build_hash_table.hash_table_tar_gz
        File? str_table = compose_str_table.str_table
        File? vcfeval_template_tar_gz = vcfeval_template.sdf_tar_gz
        Array[File]? vg_index = vg_build.reference_index
    }
}
