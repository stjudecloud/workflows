## [Homepage](https://github.com/coreutils/coreutils)
version 1.3

task compute_checksum {
    meta {
        description: "Generates an MD5 checksum for the input file"
        outputs: {
            md5sum: "MD5 checksum in `md5sum` format, naming the input by its file name only",
        }
    }

    parameter_meta {
        file: "Input file to generate MD5 checksum for"
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File file
        Int modify_disk_size_gb = 0
    }

    Float file_size = size(file, "GB")
    Int disk_size_gb = ceil(file_size) + 30 + modify_disk_size_gb

    String outfile_name = basename(file) + ".md5"

    command <<<
        set -euo pipefail

        # Record only the file name, not the path inside the container, so
        # `md5sum -c` works wherever the file ends up.
        checksum=$(md5sum < "~{file}" | cut -d " " -f 1)
        printf '%s  %s\n' "$checksum" "~{basename(file)}" > "~{outfile_name}"
    >>>

    output {
        File md5sum = outfile_name
    }

    requirements {
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/util:3.0.5"
        maxRetries: 1
    }
}
