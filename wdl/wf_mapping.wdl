# simple mapping pipeline, also used in resequencing

version 1.0

import "tasks/chunking.wdl" as chunking
import "tasks/pbcoretools.wdl" as pbcoretools
import "tasks/pbreports.wdl" as pbreports
import "tasks/pbmm2.wdl" as mapping_tasks
import "tasks/memory.wdl" as memory
import "wf_coverage_reports.wdl"

workflow mapping {
  Int TARGET_SIZE_CCS = 300000
  input {
    File reads
    File reference
    File? target_regions_bed
    Float min_concordance = 70
    Int min_length = 50
    Boolean hq_mode = false
    Boolean zmw_mode = false
    Boolean? median_filter = false
    Boolean? strip = false
    Boolean? split_by_sample = false
    String? biosample_name
    String? pbmm2_overrides
    Boolean run_coverage = true
    Boolean run_mapping_stats = true
    Boolean run_gc_coverage_plot = true
    Boolean run_bam_consolidation = true
    # RQ vs. concordance, CCS mapping only
    Boolean? show_calibration_plot
    Int mapping_max_nchunks = 4
    # the default is CCS now
    String preset_mode = "HiFi"
    # FIXME this is still used by both the CCS and CLR implementations of SV
    String alignment_ext = ".consensusalignmentset.xml"
    String mapping_stats_module = "mapping_stats"

    Int nproc
    String log_level = "INFO"
    String? tmp_dir
    Int max_nchunks = 4
    Int mem_scale_factor = 6
    Int base_memory_mb = 0
  }

  Int max_nchunks_split = if (max_nchunks > mapping_max_nchunks) then mapping_max_nchunks else max_nchunks
  call chunking.split_dataset {
    input:
      ds_in = reads,
      max_nchunks = max_nchunks_split,
      split_mode = "zmws",
      log_level = log_level
  }

  call memory.get_input_sizes {
    input:
      bam_dataset = reads,
      fasta_dataset = reference,
      base_memory_mb = base_memory_mb,
      log_level = log_level
  }

  scatter (i_chunk in range(split_dataset.nchunks)) {
    call mapping_tasks.pbmm2_align as pbmm2 {
      input:
        unmapped = split_dataset.chunks[i_chunk],
        reference = reference,
        aln_ext = alignment_ext,
        preset_mode = preset_mode,
        min_concordance = min_concordance,
        min_length = min_length,
        hq_mode = hq_mode,
        zmw_mode = zmw_mode,
        median_filter = median_filter,
        strip = strip,
        split_by_sample = split_by_sample,
        biosample_name = biosample_name,
        pbmm2_overrides = pbmm2_overrides,
        genome_length_mb = get_input_sizes.genome_length_mb,
        mem_scale_factor = mem_scale_factor,
        base_memory_mb = base_memory_mb,
        nproc = nproc,
        log_level = log_level,
        tmp_dir = tmp_dir
    }
  }

  call chunking.gather_datasets_lite as gather_mapped_xml {
    input:
      chunks = pbmm2.mapped,
      dataset_ext = ".consensusalignmentset.xml",
      dataset_name = "'Mapped BAMs'",
      log_level = log_level
  }

  # for workflows like pb_assembly_microbial that run two separate mapping
  # steps, we only want to generate one report
  if (run_mapping_stats) {
    call pbreports.mapping_stats {
      input:
        mapped = gather_mapped_xml.gathered,
        all_reads = reads,
        report_module = mapping_stats_module,
        show_calibration_plot = show_calibration_plot,
        min_concordance = min_concordance,
        index_memory_gb = get_input_sizes.index_memory_gb,
        base_memory_mb = base_memory_mb,
        nproc = nproc,
        log_level = log_level
    }
  }

  # warning: this is slow, so some workflows run these tasks separately
  if (run_coverage) {
    call wf_coverage_reports.coverage_reports {
      input:
        mapped = gather_mapped_xml.gathered,
        reference = reference,
        target_regions_bed = target_regions_bed,
        index_memory_gb = get_input_sizes.index_memory_gb,
        base_memory_mb = base_memory_mb,
        run_gc_coverage_plot = run_gc_coverage_plot,
        nproc = nproc,
        log_level = log_level
    }
  }

  if (run_bam_consolidation) {
    call pbcoretools.auto_consolidate_alignments {
      input:
        mapped = gather_mapped_xml.gathered,
        force_consolidate = true,
        dataset_ext = ".consensusalignmentset.xml",
        log_level = log_level
    }
  }

  output {
    File mapped = gather_mapped_xml.gathered
    File? report_mapping_stats = mapping_stats.report
    File? coverage_gff = coverage_reports.coverage_gff
    File? report_coverage = coverage_reports.report_coverage
    File? report_target_coverage = coverage_reports.report_target_coverage
    # for repeat analysis this is used in a different report
    File? plot_target_coverage_png = coverage_reports.plot_target_coverage_png
    Int? genome_length_mb = get_input_sizes.genome_length_mb
    Int? index_memory_gb = get_input_sizes.index_memory_gb
    File? mapped_bam_datastore = auto_consolidate_alignments.datastore
  }
}
