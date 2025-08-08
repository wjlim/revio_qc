# Single-cell Iso-Seq

version 1.0

task lima_sc_isoseq {
  input {
    File ccsxml
    File primers
    String prefix
    Int add_memory_mb = 0

    String log_level = "INFO"
    Int nproc = 8
  }
  String output_xml = "${prefix}.5p--3p.consensusreadset.xml"
  command {
    set -e
    # FIXME this is relatively inefficient, can we do this in lima instead?
    # this just emits alarms.json if sub-Q20 reads are present
    python3 -m pbcoretools.tasks.check_for_low_quality_reads \
      --log-level INFO \
      --ignore-segmented-reads \
      `readlink -f ${ccsxml}`

    lima \
      --log-level DEBUG \
      --log-file lima_isoseq.log \
      -j ${nproc} \
      --alarms alarms.json \
      --isoseq \
      --per-read \
      --ignore-xml-biosamples \
      `readlink -f ${ccsxml}` \
      `readlink -f ${primers}` \
      ${prefix}.bam

    # get the number of S-reads for future memory allocation
    python3 -m pbcoretools.tasks.memory.get_dataset_size \
      --skip-counts \
      ${output_xml}
  }
  # lima itself takes very little memory; the rest is for the python task
  # which loads the .pbi, at 29 bytes per read, but we try to optimize this
  # by only loading raw CCS index, not segmented reads.
  Int base_memory_mb = 16384
  Int total_mem_mb = base_memory_mb + add_memory_mb
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File bam = "${prefix}.5p--3p.bam"
    # this can be emitted by either task, so lima may overwrite the output
    # of the first task, but that usually means a fatal error anyway
    File? alarms = "alarms.json"
    File num_records_txt = "numrecords.txt"
  }
}

task isoseq_tag {
  input {
    File lima_reads
    String prefix
    String design
    Int number_of_sreads_m
    Int base_memory_mb

    Int nproc = 1
    String log_level = "INFO"
  }
  String output_bam = "${prefix}.5p--3p.tagged.bam"
  command {
    isoseq tag \
      --log-level ${log_level} \
      --log-file isoseq_tag.log \
      -j ${nproc} \
      --alarms alarms.json \
      --design ${design} \
      `readlink -f ${lima_reads}` \
      ${output_bam}
  }
  # for 'dataset' (very generous, 4-cell job took 6.8GB)
  Int SCALE_FACTOR = 54
  Int total_mem_mb = base_memory_mb + (number_of_sreads_m * SCALE_FACTOR)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File bam = "${output_bam}"
    File? alarms = "alarms.json"
  }
}

task isoseq_refine {
  input {
    File tagged_reads
    File primers
    String prefix
    Int add_memory_mb

    Int nproc = 1
    String log_level = "INFO"
  }
  String output_bam = "${prefix}.5p--3p.tagged.refined.bam"
  command {
    isoseq refine \
      --log-level ${log_level} \
      -j ${nproc} \
      --alarms alarms.json \
      --require-polya \
      `readlink -f ${tagged_reads}` \
      `readlink -f ${primers}` \
      ${output_bam}
  }
  # FIXME this is excessive - the tool itself doesn't take more than 256MB -
  # but we see OOM kills on Slurm if we request less
  Int base_memory_mb = 2048
  Int total_memory_mb = base_memory_mb + add_memory_mb
  runtime {
    cpu: nproc
    memory: "${total_memory_mb}MB"
  }
  output {
    File bam = "${output_bam}"
    File report = "${prefix}.5p--3p.tagged.refined.filter_summary.report.json"
    File? alarms = "alarms.json"
  }
}

task isoseq_correct {
  input {
    File reads_in
    File tenx_barcodes
    String prefix
    String cell_barcode_finding_method = "knee"
    Int cell_barcode_percentile_cutoff = 99
    Int number_of_sreads_m
    Int base_memory_mb

    Int nproc = 1
    String log_level = "INFO"
  }
  String output_bam_1 = "${prefix}.5p--3p.tagged.refined.corrected.bam"
  String output_bam_2 = "${prefix}.5p--3p.tagged.refined.corrected.sorted.bam"
  command {
    set -e

    isoseq correct \
      --log-level DEBUG \
      --verbose \
      --log-file isoseq_correct.log \
      -j ${nproc} \
      --alarms alarms.json \
      --method ${cell_barcode_finding_method} \
      --percentile ${cell_barcode_percentile_cutoff} \
      --barcodes ${tenx_barcodes} \
      `readlink -f ${reads_in}` \
      ${output_bam_1}

    samtools sort -t CB \
      -@ ${nproc} \
      -m ${memory_per_thread}M \
      ${output_bam_1} \
      -o ${output_bam_2}
  }
  # the correct step also apparently scales with nproc
  Int memory_per_thread = 768
  Int total_mem_mb = base_memory_mb + 16384 + memory_per_thread * nproc
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File bam = "${output_bam_2}"
    File report = "${prefix}.5p--3p.tagged.refined.corrected.report.json"
    File? alarms = "alarms.json"
  }
}

task isoseq_dedup {
  input {
    File sorted_transcripts
    String prefix
    Int number_of_sreads_m
    Int base_memory_mb

    Int nproc = 1
    String log_level = "INFO"
  }
  String output_prefix = "${prefix}.5p--3p.tagged.refined.corrected.sorted.dedup"
  command {
    isoseq groupdedup \
      --log-level ${log_level} \
      --log-file isoseq_dedup.log \
      --alarms alarms.json \
      -j ${nproc} \
      `readlink -f ${sorted_transcripts}` \
      ${output_prefix}.bam
  }
  # FIXME this is not a very good guess
  Int SCALE_FACTOR = 16 * nproc
  Int total_mem_mb = base_memory_mb + 1536 + (number_of_sreads_m * SCALE_FACTOR)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File fasta = "${output_prefix}.fasta"
    File unmapped_bam = "${output_prefix}.bam"
    File? alarms = "alarms.json"
  }
}

task pbmm2_align {
  input {
    File transcripts
    File reference
    String prefix
    Int add_memory_mb = 0

    Int nproc
    String log_level = "INFO"
  }
  String output_bam = "${prefix}.mapped.bam"
  command {
    pbmm2 align \
      --log-level ${log_level} \
      --log-file pbmm2.log \
      -j ${nproc} \
      --alarms alarms.json \
      --preset ISOSEQ \
      --sort \
      --report-json mapping_stats.report.json \
      `readlink -f ${reference}` \
      `readlink -f ${transcripts}` \
      ${output_bam}
  }
  # XXX this is a human- and mouse-only application so I am hardcoding it
  Int base_memory_mb = 8192 + add_memory_mb
  Int genome_length_mb = 3300
  Int mem_scale_factor = 6
  Int total_mem_mb = base_memory_mb + (genome_length_mb * mem_scale_factor) + (nproc * 256)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File mapped_bam = "${prefix}.mapped.bam"
    File mapped_bam_bai = "${prefix}.mapped.bam.bai"
    File report = "mapping_stats.report.json"
    File? alarms = "alarms.json"
  }
}

task isoseq_collapse {
  input {
    File mapped_transcripts
    String prefix
    Int base_memory_mb

    Int nproc
    String log_level = "INFO"
  }
  String output_gff = "${prefix}.mapped_transcripts.collapse.gff"
  command {
    isoseq collapse \
      --log-level ${log_level} \
      --log-file isoseq_collapse.log \
      -j ${nproc} \
      --alarms alarms.json \
      `readlink -f ${mapped_transcripts}` \
      ${output_gff}
  }
  Int mem_total_mb = base_memory_mb + 16384 + nproc * 1024
  runtime {
    cpu: nproc
    memory: "${mem_total_mb}MB"
  }
  output {
    File gff = "${output_gff}"
    File abundance_txt = "${prefix}.mapped_transcripts.collapse.abundance.txt"
    File groups_txt = "${prefix}.mapped_transcripts.collapse.group.txt"
    File? alarms = "alarms.json"
  }
}

# NOTE this task is also used in pb_isoseq
task pigeon {
  input {
    File gff_in
    File abundance
    File reference
    String transcripts_fasta
    File groups
    File? poly_a
    File? cage
    String prefix
    Int number_of_sreads_m
    Int base_memory_mb
    Boolean run_make_seurat = true
    String filter_overrides = ""
    String make_seurat_overrides = ""
    # this should be `true` for pb_isoseq and `false` for pb_sc_isoseq (IA-457)
    Boolean pigeon_report_exclude_singletons = false


    String log_level = "INFO"
    Int nproc = 1
  }
  String sorted_gff = "${prefix}_transcripts.sorted.gff"
  String classify_out_1 = "${prefix}_classification.txt"
  String classify_out_2 = "${prefix}_classification.filtered_lite_classification.txt"
  String report_txt_out = "${prefix}_saturation.txt"
  command {
    set -e
    # FIXME pigeon should handle relative paths properly
    dataset \
      --log-level ${log_level} \
      --log-file dataset.log \
      absolutize \
      --output-xml absolutized.referenceset.xml \
      `readlink -f ${reference}`

    pigeon sort \
      --log-level ${log_level} \
      --log-file pigeon-sort.log \
      -o ${sorted_gff} \
      ${gff_in}

    pigeon classify \
      --log-level ${log_level} \
      --log-file pigeon-classify.log \
      -j ${nproc} \
      ${"--poly-a " + poly_a} \
      ${"--cage-peak " + cage} \
      --out-dir . \
      --out-prefix ${prefix} \
      --flnc ${abundance} \
      --ref absolutized.referenceset.xml \
      ${sorted_gff}

    pigeon filter \
      --log-level ${log_level} \
      --log-file pigeon-filter.log \
      --isoforms ${sorted_gff} \
      ${filter_overrides} \
      ${classify_out_1}

    pigeon report \
      --log-level ${log_level} \
      --log-file pigeon-report.log \
      ${true="--exclude-singletons" false="" pigeon_report_exclude_singletons} \
      ${classify_out_2} \
      ${report_txt_out}

    if [ "${run_make_seurat}" = "true" ]; then
      pigeon make-seurat \
        --log-level ${log_level} \
        --log-file pigeon-make-seurat.log \
        --num-threads ${nproc} \
        --annotations absolutized.referenceset.xml \
        --dedup ${transcripts_fasta} \
        --group ${groups} \
        ${make_seurat_overrides} \
        --out-dir . \
        --out-prefix ${prefix} \
        ${classify_out_2}

      tar cvzf ${prefix}.seurat_info.tar.gz \
        isoforms_seurat genes_seurat \
        ${prefix}.annotated.info.csv ${prefix}.info.csv
    fi

    # rename files to conform to marketing requirements
    mv ${classify_out_1} pigeon.classification.txt
    mv ${classify_out_2} pigeon_filtered.classification.txt
    mv ${prefix}_junctions.txt pigeon.junctions.txt
    mv ${prefix}_classification.filtered_lite_junctions.txt \
      pigeon_filtered.junctions.txt
    mv ${sorted_gff} pigeon.sorted.gff
    mv ${prefix}_transcripts.sorted.filtered_lite.gff pigeon_filtered.sorted.gff
    # very important that this does not end in .report.json
    mv ${prefix}_classification.filtered.report.json pigeon_filtered_report.json
    mv ${prefix}_classification.filtered.summary.txt pigeon_filtered.summary.txt
    mv ${prefix}.summary.txt pigeon.summary.txt
  }
  # this is all `make-seurat`
  Int SCALE_FACTOR = 450
  # Cromwell integers are 32-bit, so we need to scale down to avoid overflow
  Int total_mem_mb = base_memory_mb + 8192 + (number_of_sreads_m * SCALE_FACTOR)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File classification_txt = "pigeon.classification.txt"
    File junctions_txt = "pigeon.junctions.txt"
    File classification_filtered_txt = "pigeon_filtered.classification.txt"
    File junctions_filtered_txt = "pigeon_filtered.junctions.txt"
    File filter_reasons_txt = "${prefix}_classification.filtered_lite_reasons.txt"
    File report_classify = "${prefix}.report.json"
    File report_filter = "pigeon_filtered_report.json"
    File summary_txt = "pigeon.summary.txt"
    File filter_summary_txt = "pigeon_filtered.summary.txt"
    File saturation_txt = "${report_txt_out}"
    File sorted_transcripts_gff = "pigeon.sorted.gff"
    File filtered_gff = "pigeon_filtered.sorted.gff"
    File? seurat_info_tgz = "${prefix}.seurat_info.tar.gz"
  }
}

task isoseq_bcstats {
  input {
    File corrected_transcripts
    String cell_barcode_finding_method = "knee"
    Int cell_barcode_percentile_cutoff = 99
    Int number_of_sreads_m
    Int base_memory_mb

    String log_level = "INFO"
    Int nproc = 1
  }
  command {
    set -e
    isoseq bcstats \
      --log-level ${log_level} \
      --log-file isoseq_bcstats.log \
      -j ${nproc} \
      --alarms alarms.json \
      --method ${cell_barcode_finding_method} \
      --percentile ${cell_barcode_percentile_cutoff} \
      -o bcstats_report.tsv \
      --json bcstats.report.json \
      `readlink -f ${corrected_transcripts}`
    gzip bcstats_report.tsv
  }
  # FIXME this is too much guesswork
  Int SCALE_FACTOR = 8 * nproc
  Int total_mem_mb = base_memory_mb + 8192 + (number_of_sreads_m * SCALE_FACTOR)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "bcstats.report.json"
    File report_tsv = "bcstats_report.tsv.gz"
    File? alarms = "alarms.json"
  }
}

task pbreports_sc_isoseq {
  input {
    File ccsxml
    File report_isoseq_refine
    File report_isoseq_correct
    File report_isoseq_bcstats
    File report_mapping_stats
    File report_pigeon_classify
    File report_pigeon_filter
    File pigeon_classification
    File pigeon_classification_filtered
    File pigeon_saturation_txt
    File bcstats_report_tsv
    File? isoseq_correct_alarms
    File dedup_bam
    Int base_memory_mb

    String log_level = "INFO"
    Int nproc = 1
  }
  command {
    set -e
    # most of the memory overhead is here (because of input CCS)
    python3 -m pbreports.report.sc_isoseq_read_statistics \
      --log-level ${log_level} \
      --log-file pbreports_read_statistics.log \
      -o read_statistics.report.json \
      `readlink -f ${ccsxml}` \
      ${report_isoseq_refine} \
      ${report_isoseq_correct} \
      `readlink -f ${dedup_bam}`

    python3 -m pbreports.report.sc_isoseq_cell_statistics \
      --log-level ${log_level} \
      --log-file pbreports_cell_statistics.log \
      -o cell_statistics.report.json \
      ${report_isoseq_bcstats} \
      ${bcstats_report_tsv}

    python3 -m pbreports.report.sc_isoseq_transcript_statistics \
      --log-level ${log_level} \
      --log-file pbreports_transcript_statistics.log \
      -o transcript_statistics.report.json \
      ${"--isoseq-alarms " + isoseq_correct_alarms} \
      ${report_mapping_stats} \
      ${report_pigeon_classify} \
      ${report_pigeon_filter} \
      ${pigeon_classification} \
      ${pigeon_classification_filtered} \
      ${pigeon_saturation_txt}
  }
  runtime {
    cpu: 1
    # this is a massive overestimate, just to be safe
    memory: "${base_memory_mb}MB"
  }
  output {
    File report_read_statistics = "read_statistics.report.json"
    File report_cell_statistics = "cell_statistics.report.json"
    File report_transcript_statistics = "transcript_statistics.report.json"
    Array[File?] plot_pngs = glob("*.png")
  }
}

workflow pb_sc_isoseq {
  input {
    File eid_ccs
    File eid_barcode
    File eid_ref_dataset
    # at least one of these needs to be provided - the GUI will fill in both
    File? tenx_barcodes_3p
    File? tenx_barcodes_5p

    String kit_type = "3p"
    String isoseq_design_3p = "T-12U-16B"
    String isoseq_design_5p = "16B-10U-13X-T"
    String output_prefix = "scisoseq"
    String cell_barcode_finding_method = "knee"
    Int cell_barcode_percentile_cutoff = 99
    String pigeon_filter_overrides = ""
    String pigeon_make_seurat_overrides = ""
    Int add_memory_mb = 0

    String log_level = "INFO"
    Int nproc = 1
    Int max_nchunks = 0
    String? tmp_dir
  }
  Int BASE_MEMORY_APP = 512
  Int base_memory_mb = BASE_MEMORY_APP + add_memory_mb

  call lima_sc_isoseq {
    input:
      ccsxml = eid_ccs,
      primers = eid_barcode,
      prefix = output_prefix,
      add_memory_mb = add_memory_mb,
      nproc = nproc,
      log_level = log_level
  }
  Int number_of_sreads = read_int(lima_sc_isoseq.num_records_txt)
  Int number_of_sreads_m = number_of_sreads / 1048576

  String isoseq_design = if (kit_type == "5p") then isoseq_design_5p else isoseq_design_3p
  File? tenx_barcodes = if (kit_type == "5p") then tenx_barcodes_5p else tenx_barcodes_3p

  call isoseq_tag {
    input:
      lima_reads = lima_sc_isoseq.bam,
      prefix = output_prefix,
      design = isoseq_design,
      number_of_sreads_m = number_of_sreads_m,
      base_memory_mb = base_memory_mb,
      nproc = nproc,
      log_level = log_level
  }

  call isoseq_refine {
    input:
      tagged_reads = isoseq_tag.bam,
      primers = eid_barcode,
      prefix = output_prefix,
      add_memory_mb = add_memory_mb,
      nproc = nproc,
      log_level = log_level
  }

  call isoseq_correct {
    input:
      reads_in = isoseq_refine.bam,
      tenx_barcodes = select_first([tenx_barcodes]),
      prefix = output_prefix,
      cell_barcode_finding_method = cell_barcode_finding_method,
      cell_barcode_percentile_cutoff = cell_barcode_percentile_cutoff,
      number_of_sreads_m = number_of_sreads_m,
      base_memory_mb = base_memory_mb,
      nproc = nproc,
      log_level = log_level
  }

  call isoseq_dedup {
    input:
      sorted_transcripts = isoseq_correct.bam,
      number_of_sreads_m = number_of_sreads_m,
      base_memory_mb = base_memory_mb,
      prefix = output_prefix,
      nproc = nproc,
      log_level = log_level
  }

  call pbmm2_align {
    input:
      transcripts = isoseq_dedup.unmapped_bam,
      reference = eid_ref_dataset,
      add_memory_mb = add_memory_mb,
      prefix = output_prefix,
      nproc = nproc,
      log_level = log_level
  }

  call isoseq_collapse {
    input:
      mapped_transcripts = pbmm2_align.mapped_bam,
      prefix = output_prefix,
      base_memory_mb = base_memory_mb,
      nproc = nproc,
      log_level = log_level
  }

  call isoseq_bcstats {
    input:
      corrected_transcripts = isoseq_correct.bam,
      number_of_sreads_m = number_of_sreads_m,
      cell_barcode_finding_method = cell_barcode_finding_method,
      cell_barcode_percentile_cutoff = cell_barcode_percentile_cutoff,
      base_memory_mb = base_memory_mb,
      nproc = nproc,
      log_level = log_level
  }

  call pigeon {
    input:
      gff_in = isoseq_collapse.gff,
      abundance = isoseq_collapse.abundance_txt,
      reference = eid_ref_dataset,
      transcripts_fasta = isoseq_dedup.fasta,
      groups = isoseq_collapse.groups_txt,
      prefix = output_prefix,
      number_of_sreads_m = number_of_sreads_m,
      filter_overrides = pigeon_filter_overrides,
      make_seurat_overrides = pigeon_make_seurat_overrides,
      base_memory_mb = base_memory_mb,
      nproc = nproc,
      log_level = log_level
  }

  call pbreports_sc_isoseq {
    input:
      ccsxml = eid_ccs,
      report_mapping_stats = pbmm2_align.report,
      report_isoseq_refine = isoseq_refine.report,
      report_isoseq_correct = isoseq_correct.report,
      report_isoseq_bcstats = isoseq_bcstats.report,
      report_pigeon_classify = pigeon.report_classify,
      report_pigeon_filter = pigeon.report_filter,
      pigeon_classification = pigeon.classification_txt,
      pigeon_classification_filtered = pigeon.classification_filtered_txt,
      pigeon_saturation_txt = pigeon.saturation_txt,
      isoseq_correct_alarms = isoseq_correct.alarms,
      bcstats_report_tsv = isoseq_bcstats.report_tsv,
      base_memory_mb = base_memory_mb,
      dedup_bam = isoseq_dedup.unmapped_bam,
      log_level = log_level
  }

  output {
    File report_sc_isoseq_read_statistics = pbreports_sc_isoseq.report_read_statistics
    File report_sc_isoseq_cell_statistics = pbreports_sc_isoseq.report_cell_statistics
    File report_sc_isoseq_transcript_statistics = pbreports_sc_isoseq.report_transcript_statistics
    File bcstats_report_tsv = isoseq_bcstats.report_tsv
    File dedup_fasta = isoseq_dedup.fasta
    File collapse_groups = isoseq_collapse.groups_txt
    # pigeon outputs
    File mapped_transcripts_gff = pigeon.sorted_transcripts_gff
    File mapped_transcripts_filtered_gff = pigeon.filtered_gff
    File classification_txt = pigeon.classification_txt
    File junctions_txt = pigeon.junctions_txt
    File classification_filtered_txt = pigeon.classification_filtered_txt
    File junctions_filtered_txt = pigeon.junctions_filtered_txt
    File? seurat_info_tgz = pigeon.seurat_info_tgz
    # BAM file names
    String mapped_bam_fn = pbmm2_align.mapped_bam
    String mapped_bam_bai_fn = pbmm2_align.mapped_bam_bai
    String unmapped_bam_fn = isoseq_dedup.unmapped_bam
    File? pigeon_summary_txt = pigeon.summary_txt
    File? pigeon_filter_summary_txt = pigeon.filter_summary_txt
    # this is specified as plain JSON to avoid GUI display
    File? pigeon_filter_report = pigeon.report_filter
  }

  meta {
    name: "Single-Cell Iso-Seq"
    tags: "ccs isoseq analysis"
  }

  parameter_meta {
    eid_barcode: {
      name: "Primer Set",
      uuid: "3332ee2d-56dc-07b0-fbcc-d7f6158a7a65"
    }
    eid_ref_dataset: {
      name: "Reference Set",
      uuid: "ba3866bf-2aba-7c99-0570-0d6709174e4a",
      requiredTags: "mas_seq"
    }
    kit_type: {
      name: "Kit Type",
      description: "This determines which set of 10x primers and barcode sequences to use, and also affects the design setting.",
      choices: ["3p", "5p"],
      choiceLabels: ["10x 3' kit", "10x 5' kit"],
      style: "radio",
      advanced: false
    }
    isoseq_design_3p: {
      name: "Single Cell Barcode and UMI Design for 3'",
      description: "Single Cell Barcode and UMI Design for 3' kits, for example T-12U-16B.  The workflow will choose the appropriate design for the kit type.",
      advanced: true
    }
    isoseq_design_5p: {
      name: "Single Cell Barcode and UMI Design for 5'",
      description: "Single Cell Barcode and UMI Design for 5' kits, for example T-12U-16B.  The workflow will choose the appropriate design for the kit type.",
      advanced: true
    }
    # The '${SMRT_DATA}' component will be replaced with the actual path to
    # bundled data in the SL tarball by the pipeline templates service.
    # CLI users will need to specify this manually.
    tenx_barcodes_3p: {
      name: "10x Barcodes for 3' (text, gzipped)",
      description: "10x barcodes for 3' kits as gzipped text, one barcode per line.  The workflow will choose the appropriate barcodes for the kit type.",
      default: "$\{SMRT_DATA}/barcodes/10X_Barcodes/3M-february-2018-REVERSE-COMPLEMENTED.txt.gz",
      advanced: true
    }
    tenx_barcodes_5p: {
      name: "10x Barcodes for 5' (text, gzipped)",
      description: "10x barcodes for 5' kits as gzipped text, one barcode per line.  The workflow will choose the appropriate barcodes for the kit type.",
      default: "$\{SMRT_DATA}/barcodes/10X_Barcodes/737K_august_2016.txt.gz",
      advanced: true
    }
    pigeon_filter_overrides: {
      name: "Advanced pigeon filter options",
      advanced: true,
      hidden: false
    }
    pigeon_make_seurat_overrides: {
      name: "Advanced pigeon make-seurat options",
      advanced: true,
      hidden: false
    }
    pigeon_summary_txt: {
      name: "Pigeon summary",
      fileTypeId: "PacBio.FileTypes.txt"
    }
    pigeon_filter_summary_txt: {
      name: "Pigeon filtered summary",
      fileTypeId: "PacBio.FileTypes.txt"
    }
    pigeon_filter_report: {
      name: "Pigeon filtering report",
      fileTypeId: "PacBio.FileTypes.json"
    }
  }
}
