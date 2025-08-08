version 1.0

# General-purpose alignment (should be chunked by ZMWs)
task pbmm2_align {
  input {
    File unmapped
    File? reference
    String aln_ext = ".alignmentset.xml"
    String? preset_mode
    Float min_concordance = 70
    Int min_length = 50
    Boolean hq_mode = false
    Boolean zmw_mode = false
    String? biosample_name
    String? pbmm2_overrides
    Boolean? median_filter = false
    Boolean? strip = false
    Boolean? split_by_sample = false

    Int nproc = 1
    String log_level = "DEBUG"
    String? tmp_dir

    #FIXME these are all bad approximations
    Int genome_length_mb = 3300
    Int mem_scale_factor = 4
    Int base_memory_mb = 0
    Int min_memory_mb = 16384
  }
  command {
    set -vex
    ${"TMPDIR=" + tmp_dir} \
    pbmm2 \
      align \
      `readlink -f ${reference}` \
      `readlink -f ${unmapped}` \
      mapped${aln_ext} \
      --sort \
      --min-gap-comp-id-perc ${min_concordance} \
      --min-length ${min_length} \
      --sample "${biosample_name}" \
      --report-json mapping_stats.report.json \
      ${true="--median-filter" false="" median_filter} \
      ${true="--zmw" false="" zmw_mode} \
      ${true="--hqregion" false="" hq_mode} \
      ${"--preset " + preset_mode} \
      ${true="--strip" false="" strip} \
      ${pbmm2_overrides} \
      ${true="--split-by-sample" false="" split_by_sample} \
      -j ${nproc} \
      --log-level ${log_level} \
      --log-file pbmm2.log \
      --alarms alarms.json
    # special handling for split_by_sample=true
    (ls mapped${aln_ext}) || ( \
    cp mapped.json mapped.datastore.json && \
    python3 \
      -m pbcoretools.tasks.dataset_to_datastore \
      mapped.datastore.json \
      mapped${aln_ext}
    )
    if [ -f "mapped.bam" ]; then
      echo "`pwd`/mapped.bam" > mapped_bam.fofn
      echo "`pwd`/mapped.bam.bai" > mapped_bam_bai.fofn
    fi
  }
  #FIXME this is poorly understood or validated
  # we do not use precalculated indices in our references, so we need to index
  # on the fly which consumes more memory
  Int NPROC_SCALE_FACTOR = 384
  Int total_mem_mb = min_memory_mb + base_memory_mb + (genome_length_mb * mem_scale_factor) + (nproc * NPROC_SCALE_FACTOR)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File mapped = "mapped${aln_ext}"
    File report = "mapping_stats.report.json"
    File? bam_datastore = "mapped.datastore.json"
    File? mapped_bam = "mapped.bam"
    File? mapped_bam_bai = "mapped.bam.bai"
  }
}

task pbmm2_align_hifi {
  input {
    File unmapped
    File reference
    Int i_chunk = -1
    Float min_concordance = 70
    Int min_length = 50
    String? biosample_name
    String? pbmm2_overrides
    String prefix = ""
    Int base_memory_mb

    Int nproc = 1
    String log_level = "DEBUG"
    String? tmp_dir

    Int genome_length_mb = 3300
  }
  String output_prefix = if (i_chunk >= 0) then "${prefix}mapped-${i_chunk}" else "${prefix}mapped"
  command {
    set -vex

    pbmm2 \
      align \
      --log-level ${log_level} \
      --log-file pbmm2.log \
      --alarms alarms.json \
      -j ${nproc} \
      --sort \
      --preset HiFi \
      --report-json mapping_stats.report.json \
      --min-gap-comp-id-perc ${min_concordance} \
      --min-length ${min_length} \
      --sample "${biosample_name}" \
      ${pbmm2_overrides} \
      `readlink -f ${reference}` \
      `readlink -f ${unmapped}` \
      ${output_prefix}.bam

    dataset create \
      --generateIndices \
      --type ConsensusAlignmentSet \
      --name "Mapped Reads (chunk ${i_chunk})" \
      ${output_prefix}.consensusalignmentset.xml \
      ${output_prefix}.bam

    # extract mapped read count from report - this is useful later if we
    # need to filter out empty mapping results
    python3 <<EOF
    from pbcommand.pb_io import load_report_from_json
    report = load_report_from_json("mapping_stats.report.json")
    attrs = dict((attr.id, attr.value) for attr in report.attributes)
    with open("number_of_mapped_reads.txt", "wt") as txt_out:
      txt_out.write(str(attrs["mapped_reads_n"]))
    EOF
  }
  # we do not use precalculated indices in our references, so we need to index
  # on the fly which consumes more memory
  Int mem_scale_factor = 6
  Int total_mem_mb = base_memory_mb + 8192 + (genome_length_mb * mem_scale_factor) + (nproc * 384)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File mapped_bam = "${output_prefix}.bam"
    File mapped_bam_bai = "${output_prefix}.bam.bai"
    File mapped_xml = "${output_prefix}.consensusalignmentset.xml"
    File report = "mapping_stats.report.json"
    Int number_of_mapped_reads = read_int("number_of_mapped_reads.txt")
  }
}
