version 1.3

task mutect2 {
    meta {
        description: "Run GATK Mutect2 somatic variant calling workflow"
        outputs: {
            somatic_vcf: "VCF file with somatic variants called by Mutect2",
            somatic_vcf_index: "Index file for the Mutect2 somatic variants VCF",
            stats: "VCF file with statistics about the Mutect2 somatic variant calls",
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
        normal_sample_name: {
            description: "Name of the normal sample. Must match the `SM` tag in the normal BAM's read groups.",
            help: "If not provided, it is read from the normal BAM with `gatk GetSampleName`.",
        }
        tumor_sample_name: {
            description: "Name of the tumor sample. Must match the `SM` tag in the tumor BAM's read groups.",
            help: "If not provided, Mutect2 treats every sample that isn't the normal sample as tumor.",
        }
        output_prefix: "Prefix for output file. The extension '.vcf.gz' will be added."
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
        # SECURITY: untrusted input, see "Untrusted string inputs" in best-practices.md
        env String? normal_sample_name
        # SECURITY: untrusted input, see "Untrusted string inputs" in best-practices.md
        env String? tumor_sample_name
        String output_prefix = "mutect2_somatic_variants"
        Int threads = 4
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 2) + ceil(size(normal_bam, "GB")
        * 2) + ceil(size(tumor_bam, "GB") * 2) + 20 + modify_disk_size_gb

    # Tumor and normal are linked into separate folders so BAMs with the same
    # file name can't overwrite each other.
    String tumor = "tumor/" + basename(tumor_bam)
    String normal = "normal/" + basename(normal_bam)
    String germline = basename(select_first([germline_resource_vcf, ""]))
    String panel = basename(select_first([panel_of_normals_vcf, ""]))

    command <<<
        set -euo pipefail

        ref_fasta=~{sub(basename(reference_fasta, ".gz"), "\\.(fasta|fa)$", "")}
        if [[ "~{reference_fasta}" == *.gz ]]; then
            gunzip -c "~{reference_fasta}" > "$ref_fasta.fa"
        else
            ln -sf "~{reference_fasta}" "$ref_fasta.fa"
        fi
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fa.fai"
        ln -sf "~{reference_fasta_dict}" "$ref_fasta.dict"

        mkdir tumor normal
        ln -sf "~{tumor_bam}" "~{tumor}"
        ln -sf "~{tumor_bam_index}" "~{tumor}.bai"
        ln -sf "~{normal_bam}" "~{normal}"
        ln -sf "~{normal_bam_index}" "~{normal}.bai"

        # Each resource is linked whenever it is given, so Mutect2 is never
        # pointed at a missing file. Indexes keep their own extension (`.tbi`
        # for `.vcf.gz`, `.idx` for plain `.vcf`).
        if ~{defined(germline_resource_vcf)}; then
            ln -sf "~{germline_resource_vcf}" "~{germline}"
        fi
        if ~{defined(germline_resource_vcf_index)}; then
            germline_index="~{germline_resource_vcf_index}"
            ln -sf "$germline_index" "~{germline}.${germline_index##*.}"
        fi
        if ~{defined(panel_of_normals_vcf)}; then
            ln -sf "~{panel_of_normals_vcf}" "~{panel}"
        fi
        if ~{defined(panel_of_normals_vcf_index)}; then
            panel_index="~{panel_of_normals_vcf_index}"
            ln -sf "$panel_index" "~{panel}.${panel_index##*.}"
        fi

        normal_sample_name="${normal_sample_name:-}"
        if [ -z "$normal_sample_name" ]; then
            gatk GetSampleName -I "~{normal}" -O normal_sample_name.txt
            normal_sample_name=$(cat normal_sample_name.txt)
            rm normal_sample_name.txt
        fi

        tumor_args=()
        if [ -n "${tumor_sample_name:-}" ]; then
            tumor_args+=(-tumor "$tumor_sample_name")
        fi

        gatk Mutect2 \
            -R "$ref_fasta.fa" \
            -I "~{tumor}" \
            -I "~{normal}" \
            -normal "$normal_sample_name" \
            "${tumor_args[@]}" \
            ~{if defined(germline_resource_vcf)
                then "-germline-resource '" + germline + "'"
                else ""} \
            ~{if defined(panel_of_normals_vcf)
                then "-panel-of-normals '" + panel + "'"
                else ""} \
            -O "~{output_prefix}.vcf.gz" \
            --native-pair-hmm-threads "~{threads}"

        rm -r tumor normal
        find . -maxdepth 1 -type l -delete
    >>>

    output {
        File somatic_vcf = "~{output_prefix}.vcf.gz"
        File somatic_vcf_index = "~{output_prefix}.vcf.gz.tbi"
        File stats = "~{output_prefix}.vcf.gz.stats"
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
        String prefix = basename(unfiltered_somatic_vcf, ".vcf.gz") + "_filtered"
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 2) + ceil(size(
        unfiltered_somatic_vcf, "GB"
    ) * 2) + 20 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        ref_fasta=~{sub(basename(reference_fasta, ".gz"), "\\.(fasta|fa)$", "")}
        if [[ "~{reference_fasta}" == *.gz ]]; then
            gunzip -c "~{reference_fasta}" > "$ref_fasta.fa"
        else
            ln -sf "~{reference_fasta}" "$ref_fasta.fa"
        fi
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fa.fai"
        ln -sf "~{reference_fasta_dict}" "$ref_fasta.dict"

        ln -sf "~{unfiltered_somatic_vcf}" "~{basename(unfiltered_somatic_vcf)}"
        unfiltered_index="~{unfiltered_somatic_vcf_index}"
        ln -sf "$unfiltered_index" "~{basename(unfiltered_somatic_vcf)}.${unfiltered_index##*.}"
        ln -sf "~{unfiltered_somatic_vcf_stats}" "~{basename(unfiltered_somatic_vcf_stats)}"

        gatk --java-options "-Xmx~{24000}m" \
            FilterMutectCalls \
            -R "$ref_fasta.fa" \
            -V "~{basename(unfiltered_somatic_vcf)}" \
            --contamination-table "~{contamination_table}" \
            --tumor-segmentation "~{maf_segments}" \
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
        intervals_index="~{intervals_index}"
        ln -sf "$intervals_index" "~{basename(intervals)}.${intervals_index##*.}"
        ln -sf "~{variants}" "~{basename(variants)}"
        variants_index="~{variants_index}"
        ln -sf "$variants_index" "~{basename(variants)}.${variants_index##*.}"
        ref_fasta=~{sub(basename(reference_fasta, ".gz"), "\\.(fasta|fa)$", "")}
        if [[ "~{reference_fasta}" == *.gz ]]; then
            gunzip -c "~{reference_fasta}" > "$ref_fasta.fa"
        else
            ln -sf "~{reference_fasta}" "$ref_fasta.fa"
        fi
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
