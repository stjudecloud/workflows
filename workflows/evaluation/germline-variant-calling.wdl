version 1.3

import "../../tools/clair.wdl"
import "../../tools/deepvariant.wdl"
import "../../tools/gatk4.wdl"
import "../../tools/manta.wdl"
import "../../tools/strelka.wdl"
import "../variant-calling/haplotype_caller.wdl" as hc
import "../variant-calling/haplotype_caller_dragen.wdl" as hc_dragen

workflow variant_calling {
    meta {
        description: "Runs a series of variant calling tools on a processed BAM file."
        help: "The workflow is designed to be flexible and allow users to choose which variant callers to run based on their specific needs and preferences."
        outputs: {
            clair_vcf: "VCF file produced by Clair",
            clair_full_vcf: "VCF file produced by Clair containing all variants before filtering",
            clair_merged_vcf: "VCF file produced by Clair after merging pileup and full-alignment calls",
            deepvariant_vcf: "VCF file produced by DeepVariant",
            deepvariant_vcf_index: "Tabix index for the DeepVariant VCF",
            deepvariant_gvcf: "gVCF file produced by DeepVariant",
            deepvariant_runtime_report: "Optional HTML report of runtime metrics from DeepVariant",
            deepvariant_vcf_stats: "Optional HTML report of VCF statistics from DeepVariant",
            manta_output: "Directory containing Manta structural variant calls and associated files",
            manta_log: "Log file from the Manta workflow execution",
            strelka_output: "Directory containing Strelka somatic variant calls and associated files",
            strelka_log: "Log file from the Strelka workflow execution",
            haplotype_caller_vcf: "VCF file output by GATK HaplotypeCaller after VQSR and genotype posterior calculation",
            haplotype_caller_vcf_index: "Index file for the HaplotypeCaller VCF output",
            haplotype_caller_dragen_vcf: "VCF file output by GATK HaplotypeCaller in DRAGEN mode after the DRAGEN hard filter",
            haplotype_caller_dragen_vcf_index: "Index file for the DRAGEN-mode HaplotypeCaller VCF output",
        }
        allowNestedInputs: true
    }

    parameter_meta {
        processed_bam: "Input BAM format file that has been processed and is ready for variant calling"
        processed_bam_index: "BAI index file associated with the input BAM file"
        reference_genome: "Reference genome in FASTA format that corresponds to the alignments in the input BAM file"
        reference_genome_index: "Index file for the reference genome FASTA, typically with a .fai extension"
        reference_genome_dictionary: "Dictionary file for FASTA format genome. Required if `run_haplotype_caller` or `run_haplotype_caller_dragen` is true."
        dbSNP_vcf: "dbSNP VCF file. Required if `run_haplotype_caller` is true; optional for `run_haplotype_caller_dragen`."
        dbSNP_vcf_index: "dbSNP VCF index file. Required if `dbSNP_vcf` is provided."
        str_table: "STR table for the reference, from `gatk4.compose_str_table`. Required if `run_haplotype_caller_dragen` is true."
        interval_list: {
            description: "Interval list indicating regions in which to call variants. Required if either HaplotypeCaller is run.",
            external_help: "https://gatk.broadinstitute.org/hc/en-us/articles/360035531852-Intervals-and-interval-lists",
        }
        known_indels_sites_vcfs: "Optional array of VCF files containing known indel sites to be used in variant calling and filtering"
        known_indels_sites_indices: "Optional array of index files corresponding to the known indel site VCF files"
        resources: "Optional array of additional resource files to be used in variant calling and filtering, such as additional VCFs or BED files"
        clair3_model: "Name of pre-trained Clair3 model to use for variant calling with Clair"
        run_clair: "Whether to run Clair for variant calling"
        run_deepvariant: "Whether to run DeepVariant for variant calling"
        run_haplotype_caller: "Whether to run GATK's Haplotype Caller for variant calling"
        run_haplotype_caller_dragen: "Whether to run GATK's Haplotype Caller in DRAGEN mode (`haplotype_caller_dragen` workflow)"
        run_manta: "Whether to run Manta for structural variant calling"
        run_strelka: "Whether to run Strelka for variant calling"
    }

    input {
        File processed_bam
        File processed_bam_index
        File reference_genome
        File reference_genome_index
        File? reference_genome_dictionary
        #@ except: NamingConvention
        File? dbSNP_vcf
        #@ except: NamingConvention
        File? dbSNP_vcf_index
        File? str_table
        File? interval_list
        Array[File] known_indels_sites_vcfs = []
        Array[File] known_indels_sites_indices = []
        Array[Resource] resources = []
        Clair3Model clair3_model = Clair3Model.ilmn
        Boolean run_clair = true
        Boolean run_deepvariant = true
        Boolean run_haplotype_caller = true
        Boolean run_haplotype_caller_dragen = false
        Boolean run_manta = true
        Boolean run_strelka = true
    }

    if (run_clair) {
        call clair.clair3 {
            bam = processed_bam,
            bam_index = processed_bam_index,
            reference_fasta = reference_genome,
            reference_fasta_index = reference_genome_index,
            model = clair3_model,
        }
    }

    if (run_deepvariant) {
        call deepvariant.deepvariant {
            bam = processed_bam,
            bam_index = processed_bam_index,
            reference_fasta = reference_genome,
            reference_fasta_index = reference_genome_index,
        }
    }

    if (run_manta) {
        call manta.manta_germline {
            bam = processed_bam,
            bam_index = processed_bam_index,
            reference_fasta = reference_genome,
            reference_fasta_index = reference_genome_index,
        }
    }

    if (run_strelka) {
        call strelka.germline as strelka_germline {
            bam = processed_bam,
            bam_index = processed_bam_index,
            reference_fasta = reference_genome,
            reference_fasta_index = reference_genome_index,
        }
    }

    if (run_haplotype_caller) {
        call hc.haplotype_caller {
            bam = processed_bam,
            bam_index = processed_bam_index,
            interval_list = select_first([interval_list]),
            reference_fasta = reference_genome,
            reference_fasta_index = reference_genome_index,
            reference_dict = select_first([reference_genome_dictionary]),
            dbSNP_vcf = select_first([dbSNP_vcf]),
            dbSNP_vcf_index = select_first([dbSNP_vcf_index]),
            known_indels_sites_vcfs,
            known_indels_sites_indices,
            resources,
        }
    }

    if (run_haplotype_caller_dragen) {
        call hc_dragen.haplotype_caller_dragen {
            bam = processed_bam,
            bam_index = processed_bam_index,
            reference_fasta = reference_genome,
            reference_fasta_index = reference_genome_index,
            reference_dict = select_first([reference_genome_dictionary]),
            str_table = select_first([str_table]),
            interval_list = select_first([interval_list]),
            dbSNP_vcf,
            dbSNP_vcf_index,
        }
    }

    output {
        File? clair_vcf = clair3.pileup_vcf
        File? clair_full_vcf = clair3.full_alignment_vcf
        File? clair_merged_vcf = clair3.merged_vcf
        File? deepvariant_vcf = deepvariant.vcf_output
        File? deepvariant_vcf_index = deepvariant.vcf_output_index
        File? deepvariant_gvcf = deepvariant.gvcf_output
        File? deepvariant_runtime_report = deepvariant.runtime_html
        File? deepvariant_vcf_stats = deepvariant.vcf_stats
        Directory? manta_output = manta_germline.manta_output
        File? manta_log = manta_germline.log_file
        Directory? strelka_output = strelka_germline.strelka_output
        File? strelka_log = strelka_germline.log_file
        File? haplotype_caller_vcf = haplotype_caller.vcf_final
        File? haplotype_caller_vcf_index = haplotype_caller.vcf_final_index
        File? haplotype_caller_dragen_vcf = haplotype_caller_dragen.vcf_final
        File? haplotype_caller_dragen_vcf_index = haplotype_caller_dragen.vcf_final_index
    }
}
