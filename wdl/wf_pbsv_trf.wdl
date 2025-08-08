version 1.0

import "tasks/chunking.wdl"

task pbsv_scatter_tandem_repeat_finder {
  input {
    File reference
    Int max_nchunks
    Int base_memory_mb = 0

    Int? nproc = 1
    String log_level = "INFO"
  }
  command {
    set -e
    touch .NOARCHIVE
    python3 \
      -m pbsvtools.tasks.split_ref_to_chrs \
      --log-level ${log_level} \
      --log-file split_ref_to_chrs.log \
      `readlink -f ${reference}` \
      pbsv.split_ref.csv
    python3 \
      -m pbsvtools.tasks.scatter_tandem_repeat_finder2 \
      --log-level ${log_level} \
      --log-file scatter_tandem_repeat_finder2.log \
      pbsv.split_ref.csv \
      . \
      ${max_nchunks}
  }
  Int total_mem_mb = 1024 + base_memory_mb
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File split_ref_csv = "pbsv.split_ref.csv"
    Array[File] chunks = glob("scatter_trf_chunk*.csv")
    Int nchunks = length(chunks)
  }
}

task pbsv_tandem_repeat_finder {
  input {
    File reference
    File split_ref_csv
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    python3 \
      -m pbsvtools.tasks.tandem_repeat_finder \
      --log-level ${log_level} \
      --log-file tandem_repeat_finder.log \
      `readlink -f ${reference}` \
      ${split_ref_csv} \
      pbsv.trf.bed
  }
  Int total_mem_mb = 2048 + base_memory_mb
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File tandem_repeat_bed = "pbsv.trf.bed"
  }
}

workflow wf_pbsv_tandem_repeat_finder {
  input {
    File reference
    Int base_memory_mb = 0

    # Workflow resource configuration parameters
    Int nproc = 1
    String log_level = "INFO"
    Int max_nchunks = 24
  }

  call pbsv_scatter_tandem_repeat_finder {
    input:
      reference = reference,
      max_nchunks = max_nchunks,
      base_memory_mb = base_memory_mb,
      log_level = log_level,
      nproc = 1
  }

  scatter (chunk in pbsv_scatter_tandem_repeat_finder.chunks) {
    call pbsv_tandem_repeat_finder {
      input:
        reference = reference,
        split_ref_csv = chunk,
        base_memory_mb = base_memory_mb,
        log_level = log_level,
        nproc = nproc
    }
  }

  call chunking.gather_generic as gather_bed {
    input:
      chunks = pbsv_tandem_repeat_finder.tandem_repeat_bed,
      output_file_name = "gathered.pbsv.trf.bed",
      log_level = log_level
  }

  output {
    File tandem_repeat_bed = gather_bed.gathered
  }
}
