# Dev workflow to emulate on-instrument pbreports

version 1.0

task runqc_reports {
  input {
    File eid_ccs

    String log_level = "INFO"
    Int nproc = 1
    Int add_memory_mb = 0
  }
  command {
    runqc-reports \
      --log-file runqc-reports.log \
      --log-level ${log_level} \
      --barcodes \
      --nproc ${nproc} \
      --zipfile collection.reports.zip \
      --pdf-report collection.report.pdf \
      `readlink -f ${eid_ccs}`
  }
  Int total_mem_mb = add_memory_mb + 4096 + (2048 * nproc)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File reports_zip = "collection.reports.zip"
  }
}

workflow dev_collection_reports {
  input {
    File eid_ccs

    String log_level = "INFO"
    Int nproc = 1
    Int max_nchunks = 0
    Int add_memory_mb = 0
  }

  call runqc_reports {
    input:
      eid_ccs = eid_ccs,
      nproc = nproc,
      log_level = log_level,
      add_memory_mb = add_memory_mb
  }

  output {
    File reports_zip = runqc_reports.reports_zip
  }
}
