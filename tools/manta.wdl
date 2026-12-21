version 1.3

task manta_germline {
    meta {
        description: "Run Manta structural variant and indel caller"
        outputs: {
            manta_output: "Directory containing Manta variant calls",
            log_file: "Log file from the Manta workflow execution",
        }
    }

    parameter_meta {
        reference_fasta: "Reference genome in FASTA format"
        reference_fasta_index: "Index file for the reference genome FASTA"
        bam: "Input BAM file with aligned reads"
        bam_index: "Index file for the input BAM file"
        calling_regions_bed: "Optional BED file specifying regions to call variants"
        calling_regions_index: "Index file for the calling regions BED file"
        output_dir: "Directory to store Manta output"
        exome: "Whether to run Manta in exome mode, which disables high depth filters for calling variants in exome data"
        threads: "Number of threads to use"
        modify_disk_size_gb: "Additional disk size in GB to allocate"
    }

    input {
        File reference_fasta
        File reference_fasta_index
        File bam
        File bam_index
        File? calling_regions_bed
        File? calling_regions_index
        String output_dir = "manta_output"
        Boolean exome = false
        Int threads = 20
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 2) + ceil(size(bam, "GB")) + 20
        + modify_disk_size_gb

    String filename = basename(bam)
    String calling_regions_name = basename(select_first([calling_regions_bed, "unused"]))

    command <<<
        set -euo pipefail

        ref_fasta=~{basename(reference_fasta, ".gz")}
        if [[ "~{reference_fasta}" == *.gz ]]; then
            gunzip -c "~{reference_fasta}" > "$ref_fasta"
        else
            ln -sf "~{reference_fasta}" "$ref_fasta"
        fi
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fai"

        ln -s "~{bam}" "~{filename}"
        ln -s "~{bam_index}" "~{filename}.bai"

        ~{if defined(calling_regions_bed) && defined(calling_regions_index)
            then "ln -sf '~{calling_regions_bed}' '~{calling_regions_name}' && ln -sf '~{
                calling_regions_index
            }' '~{calling_regions_name}.tbi'"
            else ""}

        configManta.py \
            --bam "~{filename}" \
            --referenceFasta "$ref_fasta" \
            ~{if defined(calling_regions_bed) && defined(calling_regions_index)
                then "--callRegions '" + calling_regions_name + "'"
                else ""} \
            ~{if exome then "--exome" else ""} \
            --runDir "~{output_dir}"

        "~{output_dir}/runWorkflow.py" -j "~{threads}"

        rm -rf "$ref_fasta" "$ref_fasta.fai" "~{filename}" "~{filename}.bai" "~{
            calling_regions_name
        }" "~{calling_regions_name}.tbi"
    >>>

    output {
        Directory manta_output = output_dir
        File log_file = "~{output_dir}/workspace/pyflow.data/logs/pyflow_log.txt"
    }

    requirements {
        container: "quay.io/biocontainers/manta:1.6.0--py27h9948957_6"
        cpu: threads
        memory: "25 GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}

task manta_somatic {
    meta {
        description: "Run Manta structural variant and indel caller in somatic mode"
        outputs: {
            manta_output: "Directory containing Manta variant calls",
            indel_candidates: "VCF file with candidate small indels",
            indel_candidates_index: "Index file for the candidate small indels VCF",
            sv_candidates: "VCF file with candidate structural variants",
            sv_candidates_index: "Index file for the candidate structural variants VCF",
            somatic_sv: "VCF file with candidate somatic structural variants",
            somatic_sv_index: "Index file for the candidate somatic structural variants VCF",
            diploid_sv: "VCF file with candidate diploid structural variants",
            diploid_sv_index: "Index file for the candidate diploid structural variants VCF",
            log_file: "Log file from the Manta workflow execution",
        }
    }

    parameter_meta {
        reference_fasta: "Reference genome in FASTA format"
        reference_fasta_index: "Index file for the reference genome FASTA"
        tumor_bam: "Input BAM file with aligned reads from tumor sample"
        tumor_bam_index: "Index file for the tumor BAM file"
        normal_bam: "Input BAM file with aligned reads from normal sample"
        normal_bam_index: "Index file for the normal BAM file"
        calling_regions_bed: "Optional BED file specifying regions to call variants"
        calling_regions_index: "Index file for the calling regions BED file"
        output_dir: "Directory to store Manta output"
        exome: "Whether to run Manta in exome mode, which disables high depth filters for calling variants in exome data"
        threads: "Number of threads to use"
        modify_disk_size_gb: "Additional disk size in GB to allocate"
    }

    input {
        File reference_fasta
        File reference_fasta_index
        File tumor_bam
        File tumor_bam_index
        File normal_bam
        File normal_bam_index
        File? calling_regions_bed
        File? calling_regions_index
        String output_dir = "manta_output"
        Boolean exome = false
        Int threads = 20
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 2) + ceil(size(tumor_bam, "GB"))
        + ceil(size(normal_bam, "GB")) + 20 + modify_disk_size_gb

    # Tumor and normal are linked into separate folders so BAMs with the same
    # file name can't overwrite each other.
    String tumor = "tumor/" + basename(tumor_bam)
    String normal = "normal/" + basename(normal_bam)
    String calling_regions_name = basename(select_first([calling_regions_bed, "unused"]))

    command <<<
        set -euo pipefail

        ref_fasta=~{basename(reference_fasta, ".gz")}
        if [[ "~{reference_fasta}" == *.gz ]]; then
            gunzip -c "~{reference_fasta}" > "$ref_fasta"
        else
            ln -sf "~{reference_fasta}" "$ref_fasta"
        fi
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fai"

        mkdir tumor normal
        ln -sf "~{tumor_bam}" "~{tumor}"
        ln -sf "~{tumor_bam_index}" "~{tumor}.bai"
        ln -sf "~{normal_bam}" "~{normal}"
        ln -sf "~{normal_bam_index}" "~{normal}.bai"

        ~{if defined(calling_regions_bed) && defined(calling_regions_index)
            then "ln -sf '~{calling_regions_bed}' '~{calling_regions_name}' && ln -sf '~{
                calling_regions_index
            }' '~{calling_regions_name}.tbi'"
            else ""}

        configManta.py \
            --normalBam "~{normal}" \
            --tumorBam "~{tumor}" \
            --referenceFasta "$ref_fasta" \
            ~{if exome then "--exome" else ""} \
            ~{if defined(calling_regions_bed) && defined(calling_regions_index)
                then "--callRegions '" + calling_regions_name + "'"
                else ""} \
            --runDir "~{output_dir}"

        "~{output_dir}/runWorkflow.py" -j "~{threads}"

        rm -rf "$ref_fasta" "$ref_fasta.fai" tumor normal "~{calling_regions_name}" "~{
            calling_regions_name
        }.tbi"
    >>>

    output {
        Directory manta_output = output_dir
        File indel_candidates = "~{output_dir}/results/variants/candidateSmallIndels.vcf.gz"
        File indel_candidates_index = "~{output_dir}/results/variants/candidateSmallIndels.vcf.gz.tbi"
        File sv_candidates = "~{output_dir}/results/variants/candidateSV.vcf.gz"
        File sv_candidates_index = "~{output_dir}/results/variants/candidateSV.vcf.gz.tbi"
        File somatic_sv = "~{output_dir}/results/variants/somaticSV.vcf.gz"
        File somatic_sv_index = "~{output_dir}/results/variants/somaticSV.vcf.gz.tbi"
        File diploid_sv = "~{output_dir}/results/variants/diploidSV.vcf.gz"
        File diploid_sv_index = "~{output_dir}/results/variants/diploidSV.vcf.gz.tbi"
        File log_file = "~{output_dir}/workspace/pyflow.data/logs/pyflow_log.txt"
    }

    requirements {
        container: "quay.io/biocontainers/manta:1.6.0--py27h9948957_6"
        cpu: threads
        memory: "25 GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}
