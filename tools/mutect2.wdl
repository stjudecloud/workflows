version 1.3

task mutect2 {
    meta {
        description: "Run GATK Mutect2 somatic variant calling workflow"
        outputs: {
            somatic_vcf: "VCF file with somatic variants called by Mutect2",
            somatic_vcf_index: "Index file for the Mutect2 somatic variants VCF",
            stats: "VCF file with statistics about the Mutect2 somatic variant calls",
            f1r2_tar_gz: "F1R2 counts for `LearnReadOrientationModel` (`--f1r2-tar-gz`)",
        }
    }

    parameter_meta {
        reference_fasta: "Reference genome in FASTA format"
        reference_fasta_index: "Index file for the reference genome FASTA"
        reference_fasta_dict: "Dictionary file for the reference genome FASTA"
        normal_bam: "Input BAM file with aligned reads for normal sample"
        normal_bam_index: "Index file for the normal BAM file"
        tumor_bam: "Input BAM file with aligned reads for tumor sample"
        tumor_bam_index: "Index file for the tumor BAM file"
        germline_resource_vcf: "Optional VCF file with germline variants for Mutect2, recommended to be from gnomAD or similar population resource"
        germline_resource_vcf_index: "Index file for the germline resource VCF"
        panel_of_normals_vcf: "Optional VCF file with panel of normals for Mutect2, recommended to be generated from a large set of normal samples processed with Mutect2"
        panel_of_normals_vcf_index: "Index file for the panel of normals VCF"
        intervals: {
            description: "Optional file of genomic intervals to call in (`-L`)",
            help: "Any format GATK accepts for `-L`, e.g. a Picard `.interval_list` or a BED file. Used to scatter Mutect2 across intervals; omit to call the whole genome.",
        }
        normal_sample_name: "Name of the normal sample"
        tumor_sample_name: "Name of the tumor sample"
        output_prefix: "Prefix for output files. The extensions '.vcf.gz' and '.f1r2.tar.gz' will be added."
        threads: "Number of threads to use"
        modify_disk_size_gb: "Additional disk size in GB to allocate"
    }

    input {
        File reference_fasta
        File reference_fasta_index
        File reference_fasta_dict
        File normal_bam
        File normal_bam_index
        File tumor_bam
        File tumor_bam_index
        File? germline_resource_vcf
        File? germline_resource_vcf_index
        File? panel_of_normals_vcf
        File? panel_of_normals_vcf_index
        File? intervals
        String normal_sample_name = basename(normal_bam, ".bam")
        String tumor_sample_name = basename(tumor_bam, ".bam")
        String output_prefix = "mutect2_somatic_variants"
        Int threads = 4
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 2) + ceil(size(normal_bam, "GB")
        * 2) + ceil(size(tumor_bam, "GB") * 2) + 20 + modify_disk_size_gb

    String tumor = basename(tumor_bam)
    String normal = basename(normal_bam)
    String germline = basename(select_first([germline_resource_vcf, ""]))
    String panel = basename(select_first([panel_of_normals_vcf, ""]))

    command <<<
        set -euo pipefail

        ref_fasta=~{sub(basename(reference_fasta, ".gz"), ".(fasta|fa)?$", "")}
        gunzip -c "~{reference_fasta}" > "$ref_fasta.fa" \
            || ln -sf "~{reference_fasta}" "$ref_fasta.fa"
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fa.fai"
        ln -sf "~{reference_fasta_dict}" "$ref_fasta.dict"

        ln -sf "~{tumor_bam}" "~{tumor}"
        ln -sf "~{tumor_bam_index}" "~{tumor}.bai"
        ln -sf "~{normal_bam}" "~{normal}"
        ln -sf "~{normal_bam_index}" "~{normal}.bai"

        if ~{defined(germline_resource_vcf)} && ~{defined(germline_resource_vcf_index)}; then
            ln -sf "~{germline_resource_vcf}" "~{germline}"
            ln -sf "~{germline_resource_vcf_index}" "~{germline}".tbi
        fi
        if ~{defined(panel_of_normals_vcf)} && ~{defined(panel_of_normals_vcf_index)}; then
            ln -sf "~{panel_of_normals_vcf}" "~{panel}"
            ln -sf "~{panel_of_normals_vcf_index}" "~{panel}".tbi
        fi

        gatk Mutect2 \
            -R "$ref_fasta.fa" \
            -I "~{tumor}" \
            -I "~{normal}" \
            -normal "~{normal_sample_name}" \
            -tumor "~{tumor_sample_name}" \
            ~{if defined(germline_resource_vcf)
                then "-germline-resource '" + germline + "'"
                else ""} \
            ~{if defined(panel_of_normals_vcf)
                then "-panel-of-normals '" + panel + "'"
                else ""} \
            ~{if defined(intervals)
                then "-L '" + select_first([intervals]) + "'"
                else ""} \
            --f1r2-tar-gz "~{output_prefix}.f1r2.tar.gz" \
            -O "~{output_prefix}.vcf.gz" \
            --native-pair-hmm-threads "~{threads}"

        find . -maxdepth 1 -type l -delete
    >>>

    output {
        File somatic_vcf = "~{output_prefix}.vcf.gz"
        File somatic_vcf_index = "~{output_prefix}.vcf.gz.tbi"
        File stats = "~{output_prefix}.vcf.gz.stats"
        File f1r2_tar_gz = "~{output_prefix}.f1r2.tar.gz"
    }

    requirements {
        container: "quay.io/biocontainers/gatk4:4.6.2.0--py310hdfd78af_1"
        cpu: threads
        memory: "25 GB"
        disks: "~{disk_size_gb} GB"
    }
}

task filter_mutect {
    meta {
        description: "Run GATK FilterMutectCalls to filter Mutect2 somatic variant calls"
        outputs: {
            filtered_somatic_vcf: "VCF file with filtered somatic variants from Mutect2",
            filtered_somatic_vcf_index: "Index file for the filtered Mutect2 somatic variants VCF",
        }
    }

    parameter_meta {
        unfiltered_somatic_vcf: "Input VCF file with unfiltered somatic variants from Mutect2"
        unfiltered_somatic_vcf_index: "Index file for the unfiltered Mutect2 somatic variants VCF"
        unfiltered_somatic_vcf_stats: "VCF file with statistics about the unfiltered Mutect2 somatic variant calls"
        reference_fasta: "Reference genome in FASTA format"
        reference_fasta_index: "Index file for the reference genome FASTA"
        reference_fasta_dict: "Dictionary file for the reference genome FASTA"
        contamination_table: "Table file with estimated contamination fraction and related metrics from GATK CalculateContamination"
        maf_segments: "Table file with segmented genomic intervals for MAF calculation from GATK CalculateContamination"
        orientation_priors: "Optional read-orientation artifact priors from GATK LearnReadOrientationModel (`--ob-priors`)"
        prefix: "Prefix for output file. The extension '.vcf.gz' will be added."
        modify_disk_size_gb: "Additional disk size in GB to allocate"
    }

    input {
        File unfiltered_somatic_vcf
        File unfiltered_somatic_vcf_index
        File unfiltered_somatic_vcf_stats
        File reference_fasta
        File reference_fasta_index
        File reference_fasta_dict
        File contamination_table
        File maf_segments
        File? orientation_priors
        String prefix = basename(unfiltered_somatic_vcf, ".vcf.gz") + "_filtered"
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 2) + ceil(size(
        unfiltered_somatic_vcf, "GB"
    ) * 2) + 20 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        ref_fasta=~{sub(basename(reference_fasta, ".gz"), ".(fasta|fa)?$", "")}
        gunzip -c "~{reference_fasta}" > "$ref_fasta.fa" \
             || ln -sf "~{reference_fasta}" "$ref_fasta.fa"
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fa.fai"
        ln -sf "~{reference_fasta_dict}" "$ref_fasta.dict"

        ln -sf "~{unfiltered_somatic_vcf}" "~{basename(unfiltered_somatic_vcf)}"
        ln -sf "~{unfiltered_somatic_vcf_index}" "~{basename(unfiltered_somatic_vcf_index)}"
        ln -sf "~{unfiltered_somatic_vcf_stats}" "~{basename(unfiltered_somatic_vcf_stats)}"

        gatk --java-options "-Xmx~{24000}m" \
            FilterMutectCalls \
            -R "$ref_fasta.fa" \
            -V "~{basename(unfiltered_somatic_vcf)}" \
            --contamination-table "~{contamination_table}" \
            --tumor-segmentation "~{maf_segments}" \
            ~{if defined(orientation_priors)
                then "--ob-priors '" + select_first([
                    orientation_priors,
                ]) + "'"
                else ""} \
            -O "~{prefix}.vcf.gz"

        find . -maxdepth 1 -type l -delete
    >>>

    output {
        File filtered_somatic_vcf = "~{prefix}.vcf.gz"
        File filtered_somatic_vcf_index = "~{prefix}.vcf.gz.tbi"
    }

    requirements {
        container: "quay.io/biocontainers/gatk4:4.6.2.0--py310hdfd78af_1"
        cpu: 1
        memory: "25 GB"
        disks: "~{disk_size_gb} GB"
    }
}

task calculate_contamination {
    meta {
        description: "Run GATK CalculateContamination to estimate cross-sample contamination in tumor sample"
        outputs: {
            contamination_table: "Table file with estimated contamination fraction and related metrics",
            maf_segments: "Table file with segmented genomic intervals for MAF calculation",
        }
    }

    parameter_meta {
        tumor_pileups: "Pileup summaries file for the tumor sample generated by GATK GetPileupSummaries"
        normal_pileups: {
            description: "Pileup summaries file for the normal sample generated by GATK GetPileupSummaries.",
            help: "Optional but recommended for more accurate contamination estimation.",
        }
        prefix: "Prefix for output files. The extensions '.table' and '.segments.table' will be added."
        modify_disk_size_gb: "Additional disk size in GB to allocate"
    }

    input {
        File tumor_pileups
        File? normal_pileups
        String prefix = basename(tumor_pileups, ".table")
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(tumor_pileups, "GB") * 2) + ceil(size(normal_pileups, "GB"
    ) * 2) + 20 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        gatk --java-options "-Xmx~{24000}m" \
            CalculateContamination \
            -I "~{tumor_pileups}" \
            -O "~{prefix}.contamination.table" \
            --tumor-segmentation "~{prefix}.segments.table" \
            ~{if defined(normal_pileups) then "-matched '" + normal_pileups + "'" else ""}
    >>>

    output {
        File contamination_table = "~{prefix}.contamination.table"
        File maf_segments = "~{prefix}.segments.table"
    }

    requirements {
        container: "quay.io/biocontainers/gatk4:4.6.2.0--py310hdfd78af_1"
        memory: "25 GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
        cpu: 1
    }
}

task get_pileup_summaries {
    meta {
        description: "Run GATK GetPileupSummaries to generate pileup summaries for contamination estimation"
        outputs: {
            pileup_summaries: "Table file with pileup summaries for the input BAM file over the specified variants and intervals",
        }
    }

    parameter_meta {
        bam: "Input BAM file with aligned reads"
        bam_index: "Index file for the input BAM file"
        intervals: "One or more genomic intervals over which to operate. Often the same file as `variants`"
        intervals_index: "Index file for the intervals file"
        variants: "VCF file with variants and allele frequencies to summarize pileups over."
        variants_index: "Index file for the variant VCF"
        reference_fasta: "Reference genome in FASTA format"
        reference_fasta_index: "Index file for the reference genome FASTA"
        reference_fasta_dict: "Dictionary file for the reference genome FASTA"
        prefix: "Prefix for output file. The extension '.table' will be added."
        modify_disk_size_gb: "Additional disk size in GB to allocate"
    }

    input {
        File bam
        File bam_index
        File intervals
        File intervals_index
        File variants
        File variants_index
        File reference_fasta
        File reference_fasta_index
        File reference_fasta_dict
        String prefix = basename(bam, ".bam") + "_pileup_summaries"
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(bam, "GB") * 2) + ceil(size(intervals, "GB") * 2) + ceil(
        size(variants, "GB") * 2
    ) + ceil(size(reference_fasta, "GB") * 2) + 20 + modify_disk_size_gb

    String name = basename(bam, ".bam")

    command <<<
        set -euo pipefail

        ln -sf "~{bam}" "~{name}.bam"
        ln -sf "~{bam_index}" "~{name}.bam.bai"
        ln -sf "~{intervals}" "~{basename(intervals)}"
        ln -sf "~{intervals_index}" "~{basename(intervals_index)}"
        ln -sf "~{variants}" "~{basename(variants)}"
        ln -sf "~{variants_index}" "~{basename(variants_index)}"
        ref_fasta=~{sub(basename(reference_fasta, ".gz"), ".(fasta|fa)?$", "")}
        gunzip -c "~{reference_fasta}" > "$ref_fasta.fa" \
            || ln -sf "~{reference_fasta}" "$ref_fasta.fa"
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fa.fai"
        ln -sf "~{reference_fasta_dict}" "$ref_fasta.dict"

        gatk --java-options "-Xmx~{(task.memory / (1024 * 1024)) - 3000}m" \
            GetPileupSummaries \
            --disable-bam-index-caching \
            -I "~{name}.bam" \
            -V "~{basename(variants)}" \
            -L "~{basename(intervals)}" \
            -O "~{prefix}.table"

        find . -maxdepth 1 -type l -delete
    >>>

    output {
        File pileup_summaries = "~{prefix}.table"
    }

    requirements {
        container: "quay.io/biocontainers/gatk4:4.6.2.0--py310hdfd78af_1"
        memory: "50 GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
        cpu: 1
    }
}

task merge_mutect_stats {
    meta {
        description: "Run GATK MergeMutectStats to combine the stats files of a scattered Mutect2 run"
        outputs: {
            merged_stats: "Combined Mutect2 stats file, for FilterMutectCalls",
        }
    }

    parameter_meta {
        stats: "Mutect2 stats files (`.vcf.gz.stats`), one per scattered interval set"
        output_name: "Name of the combined stats file"
    }

    input {
        Array[File]+ stats
        String output_name = "merged.vcf.gz.stats"
    }

    command <<<
        set -euo pipefail

        gatk --java-options "-Xmx2g" \
            MergeMutectStats \
            ~{sep(" ", prefix("-stats ", squote(stats)))} \
            -O "~{output_name}"
    >>>

    output {
        File merged_stats = output_name
    }

    requirements {
        container: "quay.io/biocontainers/gatk4:4.6.2.0--py310hdfd78af_1"
        cpu: 1
        memory: "4 GB"
        disks: "10 GB"
        maxRetries: 1
    }
}

task learn_read_orientation_model {
    meta {
        description: "Run GATK LearnReadOrientationModel to estimate read-orientation artifact priors (e.g. FFPE, OxoG) from Mutect2 F1R2 counts"
        outputs: {
            orientation_priors: "Artifact prior table for FilterMutectCalls `--ob-priors`",
        }
    }

    parameter_meta {
        f1r2_tar_gz: "F1R2 count archives from Mutect2 (`--f1r2-tar-gz`), one per scattered interval set"
        prefix: "Prefix for output file. The extension '.artifact-prior.tar.gz' will be added."
        memory_gb: "RAM to allocate for the task in GB"
        modify_disk_size_gb: "Additional disk size in GB to allocate"
    }

    input {
        Array[File]+ f1r2_tar_gz
        String prefix = "read_orientation_model"
        Int memory_gb = 16
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(f1r2_tar_gz, "GB") * 2) + 10 + modify_disk_size_gb
    Int java_heap_size = ceil(memory_gb * 0.9)

    command <<<
        set -euo pipefail

        gatk --java-options "-Xmx~{java_heap_size}g" \
            LearnReadOrientationModel \
            ~{sep(" ", prefix("-I ", squote(f1r2_tar_gz)))} \
            -O "~{prefix}.artifact-prior.tar.gz"
    >>>

    output {
        File orientation_priors = "~{prefix}.artifact-prior.tar.gz"
    }

    requirements {
        container: "quay.io/biocontainers/gatk4:4.6.2.0--py310hdfd78af_1"
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}
