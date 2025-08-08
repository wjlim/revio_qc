# CCS BAM/FASTX export workflow

version 1.0

import "tasks/bam2fastx.wdl"
import "tasks/pbcoretools.wdl"

task dataset_consolidate {
  input {
    File reads
    String? output_prefix
    Int add_memory_mb = 0

    String log_level = "INFO"
    Int nproc = 1
  }
  String ofn_prefix = if (defined(output_prefix)) then select_first([output_prefix]) else ""
  String ofn = "${ofn_prefix}_exported.bam"
  command {
    set -e
    dataset \
      --log-level ${log_level} \
      --log-file dataset-consolidate.log \
      consolidate \
      `readlink -f ${reads}` \
      ${ofn} \
      consolidated.consensusreadset.xml
  }
  Int total_mem_mb = add_memory_mb + 8192
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File exported_bam = "${ofn}"
    File? alarms = "alarms.json"
  }
}

workflow pb_export_ccs {
  input {
    File eid_ccs
    Boolean output_fastq = true
    Boolean output_fasta = true
    Boolean output_bam = false
    String dataset_filters = ""
    String output_prefix = ""
    # Phred score, so default is Q20
    Int filter_min_qv = 20
    Int add_memory_mb = 0

    # ignored
    Int max_nchunks = 0
    Int nproc = 1
    String log_level = "INFO"
    String? tmp_dir
  }

  call pbcoretools.dataset_filter {
    input:
      dataset = eid_ccs,
      dataset_ext = ".consensusreadset.xml",
      filters = dataset_filters,
      min_qv = filter_min_qv,
      nproc = 1,
      log_level = log_level
  }

  String output_prefix_final = if (output_prefix != "") then output_prefix else dataset_filter.original_basename

  if (output_fastq) {
    call bam2fastx.bam2fastx_archive as bam2fastq {
      input:
        reads = dataset_filter.filtered,
        format_name = "fastq",
        output_prefix = output_prefix_final,
        add_memory_mb = add_memory_mb,
        nproc = nproc,
        log_level = log_level
    }
  }

  if (output_fasta) {
    call bam2fastx.bam2fastx_archive as bam2fasta {
      input:
        reads = dataset_filter.filtered,
        format_name = "fasta",
        output_prefix = output_prefix_final,
        add_memory_mb = add_memory_mb,
        nproc = nproc,
        log_level = log_level
    }
  }

  if (output_bam) {
    call dataset_consolidate {
      input:
        reads = dataset_filter.filtered,
        output_prefix = output_prefix_final,
        add_memory_mb = add_memory_mb,
        nproc = nproc,
        log_level = log_level
    }
  }

  output {
    File? fastq_zip = bam2fastq.exports_zip
    File? fasta_zip = bam2fasta.exports_zip
    File? exported_bam = dataset_consolidate.exported_bam
  }

  meta {
    name: "Export Reads"
    description: "Export CCS reads to FASTA, FASTQ, or BAM with QV cutoff"
    tags: "ccs converters"
  }

  parameter_meta {
    output_prefix: {
      name: "Output file prefix",
      description: "Base file name for all outputs; default is automatically determined."
    }
    output_fastq: {
      name: "Output FASTQ File",
      description: "Generate a single FASTQ file containing all reads passing filter criteria.",
      hidden: false,
      advanced: false
    }
    output_fasta: {
      name: "Output FASTA File",
      description: "Generate a single FASTA file containing all reads passing filter criteria.",
      hidden: false,
      advanced: false
    }
    output_bam: {
      name: "Output BAM File",
      description: "Generate a single BAM file containing all reads passing filter criteria.",
      hidden: false,
      advanced: false
    }
    filter_min_qv: {
      name: "Min. CCS Predicted Accuracy (Phred Scale)",
      description: "Phred-scale (integer) cutoff to filter HiFi reads.  The default is 20 (Q20) or 99% predicted accuracy, the same as the default run CCS output.",
      hidden: false,
      advanced: false
    }
    fastq_zip: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "FASTQ files (ZIP archive)"
    }
    fasta_zip: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "FASTA files (ZIP archive)"
    }
    exported_bam: {
      fileTypeId: "PacBio.FileTypes.bam",
      name: "Exported BAM file"
    }
  }
}
