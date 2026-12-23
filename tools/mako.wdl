version 1.3

# [mako sort orders](https://github.com/fg-labs/mako#sort-orders)
#
# | `--order`             | Order                                      | Typical use                    |
# | --------------------- | ------------------------------------------ | ------------------------------ |
# | `coordinate`          | tid → pos → strand                         | IGV, variant calling, indexing |
# | `queryname`           | Lexicographic read name (default sub-sort) | Fast queryname sort            |
# | `queryname::natural`  | Natural numeric read name                  | samtools-compatible            |
# | `template-coordinate` | Paired reads grouped by template           | UMI grouping pipelines         |
#@ except: NamingConvention
enum SortOrder[String] {
    queryname = "queryname",
    coordinate = "coordinate",
    queryname_natural = "queryname::natural",
    template_coordinate = "template-coordinate",
}

task sort {
    meta {
        description: "Sorts the input BAM file"
        outputs: {
            sorted_bam: "The input BAM after it has been sorted according to `sort_order`",
            sorted_bam_index: "The index file for the sorted BAM file. Only produced when `write_index` is true and `sort_order` is `coordinate`.",
        }
    }

    parameter_meta {
        bam: "Input BAM format file to sort"
        sort_order: {
            description: "Order by which to sort the input BAM",
            group: "Common",
        }
        prefix: "Prefix for the sorted BAM file and accessory files. The extension `.bam` will be added."
        write_index: "Write a BAM index file for the sorted BAM file. Ignored unless `sort_order` is `coordinate`."
        verify: "Only verify sort order. Does not sort the BAM file."
        memory_gb: "RAM to allocate for task, specified in GB"
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
        ncpu: "Number of CPUs to allocate for task"
    }

    input {
        File bam
        SortOrder sort_order = SortOrder.coordinate
        String prefix = basename(bam, ".bam") + ".sorted"
        Boolean write_index = true
        Boolean verify = false
        Int memory_gb = 25
        Int modify_disk_size_gb = 0
        Int ncpu = 1
    }

    Float bam_size = size(bam, "GB")
    Int disk_size_gb = ceil(bam_size * 4) + 10 + modify_disk_size_gb

    String outfile_name = prefix + ".bam"

    Int task_mem_gb = max(memory_gb - 2, 2)  # Reserve 2GB for overhead

    # A BAM index is only valid for coordinate-sorted output
    Boolean index = sort_order == SortOrder.coordinate && write_index

    command <<<
        set -euo pipefail

        mako \
            ~{if verify then "--verify" else "-o \"~{outfile_name}\""} \
            ~{if index then "--write-index" else ""} \
            --order "~{value(sort_order)}" \
            --max-memory "~{task_mem_gb}GB" \
            --threads "~{ncpu}" \
            -i "~{bam}"
    >>>

    output {
        File? sorted_bam = outfile_name
        File? sorted_bam_index = outfile_name + ".bai"
    }

    requirements {
        cpu: ncpu
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        container: "quay.io/biocontainers/fg-mako:0.1.7--h7296c89_0"
        maxRetries: 1
    }
}
