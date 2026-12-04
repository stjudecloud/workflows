version 1.3

import "../../tools/util.wdl"

struct RemoteFile {
    meta {
        description: "A file to download, with an optional checksum"
    }

    parameter_meta {
        url: "URL to retrieve the file from"
        name: "Name of the downloaded file"
        md5: "Expected md5sum of the file. Recommended to catch corruption or an unintentional file swap."
        disk_size_gb: "Disk size in GB to allocate for the download"
    }

    String url
    String name
    String? md5
    Int disk_size_gb
}

workflow benchmark_resources {
    meta {
        name: "Benchmark Resources Download"
        description: "Downloads and checksum-verifies the truth sets and stratifications used by `benchmark-variant-calls`"
        help: "Truth sets must match the reference build of the callsets (e.g. GIAB GRCh38 benchmarks for GRCh38 no-alt callsets). Supply each truth VCF, its index and its benchmark-regions BED as separate entries."
        category: "Reference"
        outputs: {
            downloaded_files: "Downloaded files, in the order given in `files`",
        }
    }

    parameter_meta {
        files: "Files to download"
    }

    input {
        Array[RemoteFile] files
    }

    scatter (file in files) {
        call util.download {
            url = file.url,
            outfile_name = file.name,
            disk_size_gb = file.disk_size_gb,
            md5sum = file.md5,
        }
    }

    output {
        Array[File] downloaded_files = download.downloaded_file
    }
}
