## [Homepage](https://github.com/ACEnglish/truvari)
version 1.3

#@ except: NamingConvention
enum TruvariPick {
    single,
    ac,
    multi,
}

task bench {
    meta {
        description: "Benchmarks a structural variant VCF against a truth VCF with `truvari bench`"
        help: "Manta reports most deletions and duplications as symbolic alleles without sequence, so `pct_seq` defaults to 0 (sequence similarity is not required). Raise it for callers that report full allele sequence. Remove `ALT=*` records from both VCFs first (`bcftools.view` with `exclude = 'ALT=\"*\"'`), because truvari bench misclassifies them (GIAB v5.0q README); `benchmark-variant-calls` does this. For the GIAB v5.0q benchmark, use `refine = true`, `pick = ac`, `ref_dist = 2000` and `chunk_size = 5000`."
        external_help: "https://github.com/ACEnglish/truvari/wiki/bench"
        outputs: {
            summary: "JSON with TP, FP, FN, precision, recall and F1",
            results_tar_gz: "Gzipped tarball of the full truvari output directory (tp-base, tp-comp, fp and fn VCFs plus logs)",
            refined_summary: "Metrics JSON after `truvari refine` (only if `refine`); a copy of `summary` if nothing needed refining",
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
        pick: {
            description: "How many matches each call may take (`--pick`). GIAB recommends `ac` (allele count) for the v5.0q benchmark.",
            choices: [
                "single",
                "ac",
                "multi",
            ],
        }
        prefix: "Name of the output directory and prefix for the output files"
        pass_only: "Only consider PASS calls?"
        refine: "Run `truvari refine` on the result to harmonize differing representations of complex SVs (`--refine`). Requires VCFs with sample columns."
        dup_to_ins: "Treat DUP SV types as INS (`--dup-to-ins`), e.g. for CMRG, which records tandem duplications as insertions"
        pct_seq: "Minimum allele sequence similarity for a match (`--pctseq`). 0 disables sequence comparison."
        pct_size: "Minimum allele size similarity for a match (`--pctsize`)"
        ref_dist: "Maximum reference location distance for a match, in bp (`--refdist`)"
        size_min: "Minimum SV size to consider, in bp (`--sizemin`)"
        chunk_size: "Maximum reference distance between calls compared together, in bp (`--chunksize`)"
        memory_gb: "RAM to allocate for the task, in GB"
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
        TruvariPick pick = TruvariPick.single
        String prefix = basename(comp_vcf, ".vcf.gz") + ".truvari"
        Boolean pass_only = true
        Boolean refine = false
        Boolean dup_to_ins = false
        Float pct_seq = 0.0
        Float pct_size = 0.7
        Int ref_dist = 500
        Int size_min = 50
        Int chunk_size = 1000
        Int memory_gb = 8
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
            ~{if refine then "--refine" else ""} \
            ~{if dup_to_ins then "--dup-to-ins" else ""} \
            --pick ~{pick} \
            --chunksize ~{chunk_size} \
            --pctseq ~{pct_seq} \
            --pctsize ~{pct_size} \
            --refdist ~{ref_dist} \
            --sizemin ~{size_min}

        cp "~{prefix}/summary.json" "~{prefix}.summary.json"
        if ~{refine}; then
            if [ -s "~{prefix}/refine.variant_summary.json" ]; then
                cp "~{prefix}/refine.variant_summary.json" "~{prefix}.refine.summary.json"
            elif [ ! -s "~{prefix}/candidate.refine.bed" ]; then
                # no FP/FN regions to refine: the bench result is already final
                cp "~{prefix}/summary.json" "~{prefix}.refine.summary.json"
            else
                # refine only logs an error (bench still exits 0) when it cannot run
                echo "truvari refine had candidate regions but wrote no summary" >&2
                exit 1
            fi
        fi
        tar -czf "~{prefix}.tar.gz" "~{prefix}"

        rm -rf "$ref_fasta" "$ref_fasta.fai" base.vcf.gz base.vcf.gz.tbi \
            comp.vcf.gz comp.vcf.gz.tbi "~{prefix}"
    >>>

    output {
        File summary = prefix + ".summary.json"
        File results_tar_gz = prefix + ".tar.gz"
        File? refined_summary = prefix + ".refine.summary.json"
    }

    requirements {
        container: "quay.io/biocontainers/truvari:5.5.0--pyhdfd78af_1"
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}
