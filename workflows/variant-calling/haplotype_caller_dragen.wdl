version 1.3

import "../../tools/gatk4.wdl"
import "../../tools/picard.wdl"

workflow haplotype_caller_dragen {
    meta {
        description: "Calls germline variants in a single sample with GATK HaplotypeCaller in DRAGEN-GATK mode"
        help: "Follows the DRAGEN-GATK single-sample recipe in the WARP germline pipeline's maximum-quality mode: DRAGstr model calibration on the BAM, HaplotypeCaller with `--dragen-mode` and soft-clipped bases (scattered over the calling intervals), then a hard filter on `QUAL < 10.4139` (`DRAGENHardQUAL`). There is no BQSR, gVCF joint genotyping or VQSR. Spanning-event genotyping stays on; WARP's functional-equivalence mode turns it off to reproduce DRAGEN 3.4.12. Filtered records are kept and marked in the FILTER column."
        external_help: "https://broadinstitute.github.io/warp/docs/Pipelines/Whole_Genome_Germline_Single_Sample_Pipeline/README"
        outputs: {
            dragstr_params: "DRAGstr model parameters estimated on the BAM",
            raw_vcf: "Merged HaplotypeCaller VCF before hard filtering",
            raw_vcf_index: "Index file for the raw VCF",
            vcf_final: "Final VCF with the DRAGEN hard filter applied",
            vcf_final_index: "Index file for the final VCF",
        }
        allowNestedInputs: true
    }

    parameter_meta {
        bam: "Input BAM format file on which to perform germline variant calling. Must contain a single sample."
        bam_index: "BAM index file corresponding to the input BAM"
        reference_fasta: "Reference genome in FASTA format"
        reference_fasta_index: "Index for FASTA format genome"
        reference_dict: "Dictionary file for FASTA format genome"
        str_table: "STR table for the reference, from `gatk4.compose_str_table` (built by the `dnaseq-reference` workflow)"
        interval_list: "Interval list indicating regions in which to call variants"
        dbSNP_vcf: "Optional dbSNP VCF file, used to annotate the ID column of called variants"
        dbSNP_vcf_index: "dbSNP VCF index file. Required if `dbSNP_vcf` is provided."
        prefix: "Prefix for the output files"
        scatter_count: "Number of parts to split `interval_list` into. HaplotypeCaller runs once per part."
    }

    input {
        File bam
        File bam_index
        File reference_fasta
        File reference_fasta_index
        File reference_dict
        File str_table
        File interval_list
        #@ except: NamingConvention
        File? dbSNP_vcf
        #@ except: NamingConvention
        File? dbSNP_vcf_index
        String prefix = basename(bam, ".bam")
        Int scatter_count = 23
    }

    call gatk4.calibrate_dragstr_model {
        bam,
        bam_index,
        fasta = reference_fasta,
        fasta_index = reference_fasta_index,
        dict = reference_dict,
        str_table,
        outfile_name = prefix + ".dragstr_params.txt",
    }

    call picard.scatter_interval_list {
        interval_list,
        scatter_count,
    }

    scatter (index in range(scatter_interval_list.interval_count)) {
        call gatk4.haplotype_caller {
            bam,
            bam_index,
            interval_list = scatter_interval_list.interval_lists_scatter[index],
            fasta = reference_fasta,
            fasta_index = reference_fasta_index,
            dict = reference_dict,
            dbSNP_vcf,
            dbSNP_vcf_index,
            dragstr_params = calibrate_dragstr_model.dragstr_params,
            prefix = prefix + "." + index,
            dragen_mode = true,
            use_soft_clipped_bases = true,
        }
    }

    call picard.merge_vcfs {
        vcfs = haplotype_caller.vcf,
        vcfs_indexes = haplotype_caller.vcf_index,
        output_vcf_name = prefix + ".vcf.gz",
    }

    call gatk4.variant_filtration {
        vcf = merge_vcfs.merged_vcf,
        vcf_index = merge_vcfs.merged_vcf_index,
        fasta = reference_fasta,
        fasta_index = reference_fasta_index,
        dict = reference_dict,
        filter_names = ["DRAGENHardQUAL"],
        filter_expressions = ["QUAL < 10.4139"],
        prefix,
        window = 0,
    }

    output {
        File dragstr_params = calibrate_dragstr_model.dragstr_params
        File raw_vcf = merge_vcfs.merged_vcf
        File raw_vcf_index = merge_vcfs.merged_vcf_index
        File vcf_final = variant_filtration.vcf_filtered
        File vcf_final_index = variant_filtration.vcf_filtered_index
    }
}
