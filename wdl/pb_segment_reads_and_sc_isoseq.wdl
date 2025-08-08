# MAS-Seq read segmentation and single-cell Iso-Seq workflow

version 1.0

import "pb_segment_reads.wdl"
import "pb_sc_isoseq.wdl"

workflow pb_segment_reads_and_sc_isoseq {
  input {
    File eid_ccs
    File? eid_barcode
    File eid_barcode_2
    File eid_ref_dataset
    File? adapters_fasta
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

  call pb_sc_isoseq.pb_sc_isoseq {
    input:
      eid_ccs = pb_segment_reads.segmented_reads,
      eid_barcode = eid_barcode_2,
      eid_ref_dataset = eid_ref_dataset,
      kit_type = kit_type,
      tenx_barcodes_3p = tenx_barcodes_3p,
      tenx_barcodes_5p = tenx_barcodes_5p,
      isoseq_design_3p = isoseq_design_3p,
      isoseq_design_5p = isoseq_design_5p,
      output_prefix = output_prefix,
      cell_barcode_finding_method = cell_barcode_finding_method,
      cell_barcode_percentile_cutoff = cell_barcode_percentile_cutoff,
      pigeon_filter_overrides = pigeon_filter_overrides,
      pigeon_make_seurat_overrides = pigeon_make_seurat_overrides,
      add_memory_mb = add_memory_mb,
      log_level = log_level,
      nproc = nproc
  }

  output {
    File segmented_reads = pb_segment_reads.segmented_reads
    Array[File] segmented_reads_bam = pb_segment_reads.segmented_reads_bam
    Array[File] non_passing_bam = pb_segment_reads.non_passing_bam
    File report_read_segmentation = pb_segment_reads.report_read_segmentation
    File report_sc_isoseq_read_statistics = pb_sc_isoseq.report_sc_isoseq_read_statistics
    File report_sc_isoseq_cell_statistics = pb_sc_isoseq.report_sc_isoseq_cell_statistics
    File report_sc_isoseq_transcript_statistics = pb_sc_isoseq.report_sc_isoseq_transcript_statistics
    File bcstats_report_tsv = pb_sc_isoseq.bcstats_report_tsv
    File dedup_fasta = pb_sc_isoseq.dedup_fasta
    File collapse_groups = pb_sc_isoseq.collapse_groups
    # pigeon outputs
    File mapped_transcripts_gff = pb_sc_isoseq.mapped_transcripts_gff
    File mapped_transcripts_filtered_gff = pb_sc_isoseq.mapped_transcripts_filtered_gff
    File classification_txt = pb_sc_isoseq.classification_txt
    File junctions_txt = pb_sc_isoseq.junctions_txt
    File classification_filtered_txt = pb_sc_isoseq.classification_filtered_txt
    File junctions_filtered_txt = pb_sc_isoseq.junctions_filtered_txt
    File? seurat_info_tgz = pb_sc_isoseq.seurat_info_tgz
    # BAM file names
    String mapped_bam_fn = pb_sc_isoseq.mapped_bam_fn
    String mapped_bam_bai_fn = pb_sc_isoseq.mapped_bam_bai_fn
    String unmapped_bam_fn = pb_sc_isoseq.unmapped_bam_fn
  }

  meta {
    name: "Read Segmentation and Single-Cell Iso-Seq"
    tags: "ccs isoseq analysis auto-analysis"
  }

  parameter_meta {
    eid_barcode: {
      name: "Segmentation Adapter Set",
      uuid: "10ce52cd-91c5-4bb9-4cac-2233832ecb12",
      requiredTags: "mas_seq"
    }
    eid_barcode_2: {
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
      description: "This determines which set of 10X primers and barcode sequences to use, and also affects the design setting.",
      choices: ["3p", "5p"],
      choiceLabels: ["10X 3' kit", "10X 5' kit"],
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
      description: "10X barcodes for 3' kits as gzipped text, one barcode per line.  The workflow will choose the appropriate barcodes for the kit type.",
      default: "$\{SMRT_DATA}/barcodes/10X_Barcodes/3M-february-2018-REVERSE-COMPLEMENTED.txt.gz",
      advanced: true
    }
    tenx_barcodes_5p: {
      name: "10x Barcodes for 5' (text, gzipped)",
      description: "10X barcodes for 5' kits as gzipped text, one barcode per line.  The workflow will choose the appropriate barcodes for the kit type.",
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
  }
}
