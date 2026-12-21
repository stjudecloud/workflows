## **WARNING:** this workflow is experimental! Use at your own risk!
version 1.3

import "../../tools/samtools.wdl"

workflow samtools_merge {
    meta {
        name: "Merge BAMs"
        description: "Runs `samtools merge`, with optional iteration to avoid maximum command line argument length"
        category: "Utility"
        outputs: {
            merged_bam: "The BAM resulting from merging all the input BAMs",
        }
        allowNestedInputs: true
    }

    parameter_meta {
        bams: "BAMs to merge into a final BAM"
        prefix: "Prefix for output BAM."
        use_all_cores: "Use all cores? Recommended for cloud environments."
        max_length: "Maximum number of BAMs to merge before using iteration"
    }

    input {
        Array[File]+ bams
        String prefix
        Boolean use_all_cores = false
        Int max_length = 100
    }

    Int bam_length = length(bams)
    # Round up so an exact multiple of `max_length` doesn't produce an empty batch
    Int batch_count = (bam_length + max_length - 1) / max_length

    if (bam_length > max_length) {
        scatter (merge_num in range(batch_count)) {
            # Get the sublist of bams
            scatter (bam_num in range(max_length)) {
                Int num = bam_num + (merge_num * max_length)
                if (num < bam_length) {
                    File bam_list = bams[num]
                }
            }

            # Each batch needs its own output name, or `final_merge` gets
            # inputs with clashing file names.
            call samtools.merge as inner_merge {
                bams = select_all(bam_list),
                prefix = "~{prefix}.part~{merge_num}",
                attach_rg = false,
                combine_pg = false,
                use_all_cores,
            }
        }
        call samtools.merge as final_merge {
            bams = inner_merge.merged_bam,
            prefix,
            attach_rg = false,
            combine_pg = true,
            combine_rg = true,
            use_all_cores,
        }
    }

    if (bam_length <= max_length) {
        call samtools.merge as basic_merge {
            bams,
            prefix,
            attach_rg = false,
            combine_pg = false,
            use_all_cores,
        }
    }

    output {
        File merged_bam = select_first([final_merge.merged_bam, basic_merge.merged_bam])
    }
}
