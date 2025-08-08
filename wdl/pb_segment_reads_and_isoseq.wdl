# MAS-Seq read segmentation and bulk Iso-Seq workflow

version 1.0

import "pb_segment_reads.wdl"
import "pb_isoseq.wdl"

workflow pb_segment_reads_and_isoseq {
  input {
    File eid_ccs
    File? eid_barcode
    File eid_barcode_2
    File? eid_ref_dataset
    File? adapters_fasta

    File? biosamples_csv
    String? biosamples_csv_str
    Int filter_min_qv = 20
    String dataset_filters = ""

    # main window options
    Boolean run_clustering = true
    Boolean cluster_separately = false

    # Options exposed in smrtlink:
    Boolean refine_require_polya = true

    Int mapping_min_length = 50
    Float mapping_min_concordance = 95
    Float mapping_min_coverage = 99
    String? mapping_pbmm2_overrides
    Int isocollapse_max_fuzzy_junction = 5
    String pigeon_filter_overrides = ""

    Int add_memory_mb = 0

    String log_level = "INFO"
    Int nproc = 1
    # ignored
    Int max_nchunks = 1
    File? tmp_dir
  }

  call pb_segment_reads.pb_segment_reads {
    input:
      eid_ccs = eid_ccs,
      eid_barcode = eid_barcode,
      adapters_fasta = adapters_fasta,
      add_memory_mb = add_memory_mb,
      log_level = log_level,
      nproc = nproc
  }

  call pb_isoseq.pb_isoseq {
    input:
      eid_ccs = pb_segment_reads.segmented_reads,
      eid_barcode = eid_barcode_2,
      eid_ref_dataset = eid_ref_dataset,
      run_clustering = run_clustering,
      cluster_separately = cluster_separately,
      refine_require_polya = refine_require_polya,
      mapping_min_length = mapping_min_length,
      mapping_min_concordance = mapping_min_concordance,
      mapping_min_coverage = mapping_min_coverage,
      isocollapse_max_fuzzy_junction = isocollapse_max_fuzzy_junction,
      filter_min_qv = filter_min_qv,
      mapping_pbmm2_overrides = mapping_pbmm2_overrides,
      pigeon_filter_overrides = pigeon_filter_overrides,
      add_memory_mb = add_memory_mb,
      nproc = nproc,
      log_level = log_level,
      tmp_dir = tmp_dir
  }

  output {
    File segmented_reads = pb_segment_reads.segmented_reads
    Array[File] segmented_reads_bam = pb_segment_reads.segmented_reads_bam
    Array[File] non_passing_bam = pb_segment_reads.non_passing_bam
    File report_read_segmentation = pb_segment_reads.report_read_segmentation
    File report_isoseq_primers = pb_isoseq.report_isoseq_primers
    File? report_isoseq = pb_isoseq.report_isoseq
    File? report_isoseq_mapping = pb_isoseq.report_isoseq_mapping
    Array[File] datastore_refine = pb_isoseq.datastore_refine
    Array[File]? datastore_cluster = pb_isoseq.datastore_cluster
    File? collapse_abundance_joint = pb_isoseq.collapse_abundance_joint
    #File? lima_summary = pb_isoseq.lima_summary
    #File? lima_infer_log = pb_isoseq.lima_infer_log
    Array[File?]? pigeon_summary_txt = pb_isoseq.pigeon_summary_txt
    Array[File?]? pigeon_filter_summary_txt = pb_isoseq.pigeon_filter_summary_txt
    Array[File?]? pigeon_saturation_txt = pb_isoseq.pigeon_saturation_txt
    # this is specified as plain JSON to avoid GUI display
    Array[File?]? pigeon_filter_report = pb_isoseq.pigeon_filter_report
  }

  meta {
    name: "Read Segmentation and Iso-Seq"
    tags: "ccs isoseq analysis auto-analysis"
  }

  parameter_meta {
    eid_barcode: {
      name: "Segmentation Adapter Set",
      uuid: "b16188a2-249e-4f0e-fcca-7c2b9a307387",
      requiredTags: "mas_seq"
    }
    eid_barcode_2: {
      name: "Primer Set",
      uuid: "2d7ba578-6a5e-92dc-f8af-26af59617086"
    }
    eid_ref_dataset: {
      name: "Reference Set",
      uuid: "ba3866bf-2aba-7c99-0570-0d6709174e4a"
    }
    cluster_separately: {
      name: "Cluster of Barcoded Samples",
      description: "Determines whether all FLNC reads will be pooled for clustering, then demultiplexed based on pooled result.  Does not apply to non-barcoded samples.",
      advanced: false,
      style: "menu",
      choiceLabels: ["Cluster reads separately", "Pool reads and cluster together"]
    }
    run_clustering: {
      name: "Run clustering",
      hidden: true
    }
    biosamples_csv: {
      hidden: true
    }
    biosamples_csv_str: {
      hidden: true
    }
    pigeon_filter_overrides: {
      name: "Advanced pigeon filter options",
      advanced: true,
      hidden: false
    }
    pigeon_saturation_txt: {
      name: "Pigeon saturation",
      fileTypeId: "PacBio.FileTypes.txt"
    }
  }
}
