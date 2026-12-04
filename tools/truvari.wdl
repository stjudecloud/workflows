## [Homepage](https://github.com/ACEnglish/truvari)
version 1.3

task bench {
    meta {
        description: "Benchmarks a structural variant VCF against a truth VCF with `truvari bench`"
        help: "Manta reports most deletions and duplications as symbolic alleles without sequence, so `pct_seq` defaults to 0 (sequence similarity is not required). Raise it for callers that report full allele sequence. Breakend (BND) records are not evaluated by truvari bench v4."
        external_help: "https://github.com/ACEnglish/truvari/wiki/bench"
        outputs: {
            summary: "JSON with TP, FP, FN, precision, recall and F1",
            results_tar_gz: "Gzipped tarball of the full truvari output directory (tp-base, tp-comp, fp and fn VCFs plus logs)",
        }
    }

    parameter_meta {
        base_vcf: "Truth (base) SV VCF. For pipeline-vs-pipeline concordance, this is the reference pipeline's callset."
        base_vcf_index: "Tabix index for the base VCF"
        comp_vcf: "SV VCF to evaluate (comparison)"
        comp_vcf_index: "Tabix index for the comparison VCF"
        reference_fasta: "Reference genome FASTA. May be gzipped."
        reference_fasta_index: "FASTA index (.fai) for the uncompressed reference"
        include_bed: "Optional benchmark regions BED (passed to `--includebed`)"
        prefix: "Name of the output directory and prefix for the output files"
        pass_only: "Only consider PASS calls?"
        pct_seq: "Minimum allele sequence similarity for a match (`--pctseq`). 0 disables sequence comparison."
        pct_size: "Minimum allele size similarity for a match (`--pctsize`)"
        ref_dist: "Maximum reference location distance for a match, in bp (`--refdist`)"
        size_min: "Minimum SV size to consider, in bp (`--sizemin`)"
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File base_vcf
        File base_vcf_index
        File comp_vcf
        File comp_vcf_index
        File reference_fasta
        File reference_fasta_index
        File? include_bed
        String prefix = basename(comp_vcf, ".vcf.gz") + ".truvari"
        Boolean pass_only = true
        Float pct_seq = 0.0
        Float pct_size = 0.7
        Int ref_dist = 500
        Int size_min = 50
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 4) + ceil(size(base_vcf, "GB") * 4
    ) + ceil(size(comp_vcf, "GB") * 4) + 10 + modify_disk_size_gb

    String ref_name = basename(reference_fasta, ".gz")

    command <<<
        set -euo pipefail

        ref_fasta="~{ref_name}"
        gunzip -c "~{reference_fasta}" > "$ref_fasta" \
            || ln -sf "~{reference_fasta}" "$ref_fasta"
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fai"

        ln -s "~{base_vcf}" base.vcf.gz
        ln -s "~{base_vcf_index}" base.vcf.gz.tbi
        ln -s "~{comp_vcf}" comp.vcf.gz
        ln -s "~{comp_vcf_index}" comp.vcf.gz.tbi

        # truvari refuses to write into an existing directory
        truvari bench \
            -b base.vcf.gz \
            -c comp.vcf.gz \
            -f "$ref_fasta" \
            -o "~{prefix}" \
            ~{"--includebed '" + include_bed + "'"} \
            ~{if pass_only then "--passonly" else ""} \
            --pctseq ~{pct_seq} \
            --pctsize ~{pct_size} \
            --refdist ~{ref_dist} \
            --sizemin ~{size_min}

        cp "~{prefix}/summary.json" "~{prefix}.summary.json"
        tar -czf "~{prefix}.tar.gz" "~{prefix}"

        rm -rf "$ref_fasta" "$ref_fasta.fai" base.vcf.gz base.vcf.gz.tbi \
            comp.vcf.gz comp.vcf.gz.tbi "~{prefix}"
    >>>

    output {
        File summary = prefix + ".summary.json"
        File results_tar_gz = prefix + ".tar.gz"
    }

    requirements {
        container: "quay.io/biocontainers/truvari:4.1.0--pyhdfd78af_0"
        cpu: 1
        memory: "8 GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}
