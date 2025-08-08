version 1.0

task bam2fastx_archive {
  input {
    File reads
    String format_name
    String? output_prefix
    Int add_memory_mb = 0

    String log_level = "INFO"
    Int nproc = 1
  }
  String command_exe = "bam2${format_name}"
  String ofn_prefix = if (defined(output_prefix)) then select_first([output_prefix]) else "exported"
  String ofn = "${ofn_prefix}_${format_name}.zip"
  command {
    set -e

    ${command_exe} \
      --num-threads ${nproc} \
      --alarms alarms.json \
      --allow-exceptions-passthrough \
      --split-barcodes \
      ${"--output " + output_prefix} \
      -u \
      `readlink -f ${reads}`

    python3 -m zipfile -c ${ofn} *.${format_name}
  }
  Int total_mem_mb = add_memory_mb + 2048
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File exports_zip = "${ofn}"
    File? alarms = "alarms.json"
  }
}
