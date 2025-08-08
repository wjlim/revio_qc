# Target Enrichment workflow v2 (without picard)

version 1.0

import "tasks/chunking.wdl"
import "tasks/pbmm2.wdl"
import "wf_deep_variant.wdl"
import "wf_pbsv_intl.wdl"
import "wf_pbsv_trf.wdl"
import "wf_whatshap.wdl"

# To avoid any confusion over DataSet XML filters this workflow is very strict
# about splitting the input dataset by BAM file, each of which is assumed to
# represent a single sample (as output by the pb_demux_* workflows).  The
# output will be a series of chunk XMLs.
# We also need to collect FASTA files for tools that don't read our XML.
task collect_inputs {
  input {
    File eid_ccs
    File eid_ref_dataset
    File eid_bedfile
    Boolean include_fail_reads = false
    Int pad_bed_regions_bp = 3000
    Int add_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    File? tmp_dir
  }
  command {
    python3 -m pbcoretools.tasks.collect_target_enrichment_inputs \
      --log-level ${log_level} \
      --log-file pbcoretools.log \
      ${true="--include-fail-reads" false="" include_fail_reads} \
      --pad-bed-regions ${pad_bed_regions_bp} \
      ${eid_ccs} ${eid_ref_dataset} ${eid_bedfile}
  }
  Int total_memory_mb = 4096 + add_memory_mb
  runtime {
    cpu: 1
    memory: "${total_memory_mb}MB"
  }
  output {
    Array[File] chunks = glob("*.unmapped.bam")
    Array[String] sample_names = read_lines("biosamples.txt")
    File reference_fasta = "reference.fasta"
    File reference_fasta_fai = "reference.fasta.fai"
    File target_bed_in = "targets_in.bed"
    File target_bed_out = "targets.bed"
    File probe_bed_out = "probes.bed"
  }
}

# Unlike the pb_mark_duplicates workflow, this only writes a single BAM, with
# duplicate reads tagged
task pbmarkdup {
  input {
    File reads_in
    Boolean cross_library = true

    Int nproc
    String log_level = "INFO"
  }
  command {
    pbmarkdup \
      --log-level ${log_level} \
      -j ${nproc} \
      ${true="--cross-library" false="" cross_library} \
      ${reads_in} \
      deduplicated.ccs.bam
  }
  runtime {
    cpu: nproc
  }
  output {
    File deduplicated = "deduplicated.ccs.bam"
  }
}

# simplified version of the task run in the PureTarget workflow
task puretarget_qc {
  input {
    File ref_fasta
    File target_bed
    Array[String] sample_names
    Array[File] mapped_bams
    Int add_memory_mb = 0
  }

  String out_prefix = "puretarget_qc"
  command <<<
    set -e
    mapped_bams=$(for i in ~{sep=" " mapped_bams}; do echo $(readlink -f ${i}); done | tr '\n' ',' | sed 's/,$//');
    puretarget-qc \
             --catalog ~{target_bed} \
             --sample-names ~{sep="," sample_names} \
             --bams ${mapped_bams} \
             --output-prefix ~{out_prefix}
  >>>
  Int total_mem_mb = 8192 + add_memory_mb
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }

  output {
    File report = "${out_prefix}.report.json"
  }
}

task pbreports_target_enrichment_v2 {
  input {
    File demuxed_ccs
    File target_bed
    File puretarget_qc_report
    Array[File] mapped_bams
    String boxplots_target_order = "bedfile"
    Int pad_bed_regions_bp = 0
    Boolean include_fail_reads = false
    Int add_memory_mb = 0
    String log_level = "INFO"
  }
  command {
    python3 -m pbreports.report.target_enrichment_v2 \
      --log-level ${log_level} \
      --log-file pbreports.log \
      -o target_enrichment.report.json \
      --boxplots-target-order ${boxplots_target_order} \
      --boxplots-dump-csv target_data.csv \
      --samples-csv sample_summary.csv \
      --puretarget-qc-report ~{puretarget_qc_report} \
      --target-buffer ${pad_bed_regions_bp} \
      ${true="--include-fail-reads" false="" include_fail_reads} \
      --demuxed-ccs `readlink -f ${demuxed_ccs}` \
      --target-bed ${target_bed} \
      --mapped-bams ${sep=" " mapped_bams}
  }
  Int total_mem_mb = 8192 + add_memory_mb
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "target_enrichment.report.json"
    Array[File?] plot_pngs = glob("*.png")
    File? summary_csv = "sample_summary.csv"
    File? coverage_csv = "target_data.csv"
  }
}

task collect_outputs {
  input {
    Array[File] mapped_bams
    Array[File] mapped_bam_bais
    Array[File] pbsv_vcfs
    Array[File] deepvariant_vcfs

    String log_level = "INFO"
  }
  String ofn = "mapped_bams.datastore.json"
  String bams_out = "mapped_bams.zip"
  String sv_vcfs_out = "pbsv_vcfs.zip"
  String dv_vcfs_out = "deepvariant_vcfs.zip"
  command <<<
    set -e
    python3 -m zipfile -c ~{bams_out} ~{sep=" " mapped_bams} ~{sep=" " mapped_bam_bais}
    SV_VCFS="~{sep=" " pbsv_vcfs}"
    if [ "$SV_VCFS" != "" ]; then
      python3 -m zipfile -c ~{sv_vcfs_out} $SV_VCFS
    fi
    DV_VCFS="~{sep=" " deepvariant_vcfs}"
    if [ "$DV_VCFS" != "" ]; then
      python3 -m zipfile -c ~{dv_vcfs_out} $DV_VCFS
    fi

    python3 <<EOF
    from pbcommand.models.common import DataStoreFile, DataStore, FileTypes
    from pbcore.io import BamReader
    import uuid
    import json
    import os.path as op

    files = []
    input_bam_files = "~{sep=";" mapped_bams}".split(";")
    input_sv_files = "~{sep=";" pbsv_vcfs}".split(";")
    input_dv_files = "~{sep=";" deepvariant_vcfs}".split(";")
    for i, bam_file in enumerate(input_bam_files):
      bam = BamReader(bam_file)
      sample = bam.readGroupTable[0].SampleName
      bam_dsf = DataStoreFile(uuid.uuid4(),
                              source_id="pb_target_enrichment.mapped_bam",
                              type_id=FileTypes.BAM.file_type_id,
                              path=op.realpath(bam_file),
                              name=f"Mapped+Haplotagged BAM - {sample}")
      bai_dsf = DataStoreFile(uuid.uuid4(),
                              source_id="pb_target_enrichment.mapped_bam_bai",
                              type_id=FileTypes.BAMBAI.file_type_id,
                              path=op.realpath(bam_file) + ".bai",
                              name=f"Mapped+Haplotagged BAM Index - {sample}")
      files.extend([bam_dsf, bai_dsf])
      if len(input_sv_files) > 0 and input_sv_files != ['']:
        sv_vcf_file = input_sv_files[i]
        sv_dsf = DataStoreFile(uuid.uuid4(),
                               source_id="pb_target_enrichment.pbsv_vcf",
                               type_id=FileTypes.VCF.file_type_id,
                               path=op.realpath(sv_vcf_file),
                               name=f"Structural Variants VCF - {sample}")
        files.append(sv_dsf)
      if len(input_dv_files) > 0 and input_dv_files != ['']:
        dv_vcf_file = input_dv_files[i]
        dv_dsf = DataStoreFile(uuid.uuid4(),
                               source_id="pb_target_enrichment.deepvariant_vcf",
                               type_id=FileTypes.VCF.file_type_id,
                               path=op.realpath(dv_vcf_file),
                               name=f"Small Variants VCF - {sample}")
        files.append(dv_dsf)
    DataStore(files).write_json("~{ofn}")
    EOF
  >>>
  # this only reads the BAM headers
  runtime {
    cpu: 1
    memory: "2GB"
  }
  output {
    File datastore = "${ofn}"
    File mapped_bams_zip = "${bams_out}"
    File? deepvariant_vcfs_zip = "${dv_vcfs_out}"
    File? pbsv_vcfs_zip = "${sv_vcfs_out}"
  }
}

workflow pb_target_enrichment_v2 {
  input {
    File eid_ccs
    File eid_ref_dataset
    File eid_bedfile

    Boolean include_fail_reads = false
    Boolean call_variants = false
    Int filter_min_qv = 20
    Float mapping_min_concordance = 70
    Int mapping_min_length = 50
    Boolean mark_pcr_duplicates = false
    Boolean cross_library = true
    String boxplots_target_order = "bedfile"
    Int pad_bed_regions_bp = 3000

    # pbsv call parameters
    String chunk_length = "1M"
    Int min_sv_length = 20
    String? pbsv_override_args
    # pbsv v2.8.0, equivalent to --hifi
    Int min_percent_reads = 10                # -P 10
    Int min_reads_one_sample = 3              # -O 3
    Int min_reads_all_samples = 3             # -A 3
    Int min_reads_per_strand_all_samples = 0  # -S 0

    String deepvariant_docker_image = "google/deepvariant:1.6.1"
    String deepvariant_model_file = "/opt/models/pacbio"
    Boolean enable_gpu = true
    String whatshap_docker_image = "quay.io/biocontainers/whatshap:1.4--py39hc16433a_1"
    Int add_memory_mb = 0
    # parallelism is deliberately capped because of how SMRT Link interacts
    # with the Cromwell REST API
    Int max_total_chunks = 5120

    Int nproc = 1
    # in practice we should use as many chunks as possible without straining
    # cromwell, because the make_examples step is very slow and single-core;
    # however other sub-workflows like mapping are throttled
    Int max_nchunks = 1
    String log_level = "INFO"
    String? tmp_dir
  }

  call collect_inputs {
    input:
      eid_ccs = eid_ccs,
      eid_ref_dataset = eid_ref_dataset,
      eid_bedfile = eid_bedfile,
      add_memory_mb = add_memory_mb,
      pad_bed_regions_bp = pad_bed_regions_bp,
      include_fail_reads = include_fail_reads,
      log_level = log_level
  }

  if (call_variants) {
    call wf_pbsv_trf.wf_pbsv_tandem_repeat_finder as pbsv_trf {
      input:
        reference = eid_ref_dataset,
        max_nchunks = max_nchunks,
        base_memory_mb = add_memory_mb,
        log_level = log_level,
        nproc = 1
    }
  }

  # maximum number of DeepVariant make_examples chunks overall (all samples)
  Int n_samples = length(collect_inputs.chunks)
  Int max_nchunks_per_sample = if (max_total_chunks > 0) then max_total_chunks / n_samples else max_nchunks
  Int max_nchunks_dv = if (max_nchunks > max_nchunks_per_sample) then max_nchunks_per_sample else max_nchunks

  scatter (i_chunk in range(length(collect_inputs.chunks))) {
    File chunk = collect_inputs.chunks[i_chunk]
    String sample_name = collect_inputs.sample_names[i_chunk]
    String prefix = "${sample_name}."

    if (mark_pcr_duplicates) {
      call pbmarkdup {
        input:
          reads_in = chunk,
          cross_library = cross_library,
          nproc = nproc,
          log_level = log_level
      }
    }
    File unmapped = select_first([pbmarkdup.deduplicated, chunk])

    call pbmm2.pbmm2_align_hifi {
      input:
        unmapped = unmapped,
        reference = eid_ref_dataset,
        min_concordance = mapping_min_concordance,
        min_length = mapping_min_length,
        base_memory_mb = add_memory_mb,
        prefix = prefix,
        pbmm2_overrides = "--unmapped",
        biosample_name = sample_name,
        log_level = log_level,
        nproc = nproc,
    }

    if (call_variants && (pbmm2_align_hifi.number_of_mapped_reads > 0)) {
      call wf_deep_variant.wf_deep_variant as deep_variant {
        input:
          mapped_bams = [pbmm2_align_hifi.mapped_bam],
          mapped_bams_bai = [pbmm2_align_hifi.mapped_bam_bai],
          eid_ref_dataset = eid_ref_dataset,
          docker_image = deepvariant_docker_image,
          model_file = deepvariant_model_file,
          enable_gpu = enable_gpu,
          prefix = prefix,
          base_memory_mb = add_memory_mb + 1024,
          nproc = nproc,
          max_nchunks = max_nchunks_dv,
          log_level = log_level
      }

      call wf_whatshap.wf_whatshap as whatshap {
        input:
          mapped_bams = [pbmm2_align_hifi.mapped_bam],
          mapped_bams_bai = [pbmm2_align_hifi.mapped_bam_bai],
          variants_vcf = deep_variant.variants_vcf,
          variants_vcf_tbi = deep_variant.variants_vcf_index,
          reference_fasta = deep_variant.reference_fasta,
          reference_fasta_fai = deep_variant.reference_fasta_fai,
          docker_image = whatshap_docker_image,
          add_memory_mb = add_memory_mb,
          prefix = prefix,
          log_level = log_level,
          nproc = nproc
      }

      String merged_bam_fn = "${prefix}deepvariant.haplotagged.bam"
      call chunking.gather_bam as merge_haplotagged_bams {
        input:
          bam_files = whatshap.haplotagged_bams,
          output_file_name = merged_bam_fn,
          nproc = nproc
      }
 
      File tandem_repeat_bed = select_first([pbsv_trf.tandem_repeat_bed])
      call wf_pbsv_intl.pbsv_intl as pbsv {
        input:
          mapped = pbmm2_align_hifi.mapped_xml,
          reference = eid_ref_dataset,
          tandem_repeat_bed = tandem_repeat_bed,
          chunk_length = chunk_length,
          min_sv_length = min_sv_length,
          min_percent_reads = min_percent_reads,
          min_reads_one_sample = min_reads_one_sample,
          min_reads_all_samples = min_reads_all_samples,
          min_reads_per_strand_all_samples = min_reads_per_strand_all_samples,
          pbsv_override_args = pbsv_override_args,
          prefix = prefix,
          base_memory_mb = add_memory_mb,
          nproc = nproc,
          log_level = log_level,
          max_nchunks = max_nchunks,
      }
    }
  }

  Array[File] merged_bams = select_all(merge_haplotagged_bams.merged_bam)
  Array[File] merged_bam_bais = select_all(merge_haplotagged_bams.merged_bam_bai)
  Array[File] mapped_bams = if (length(merged_bams) > 0) then merged_bams else pbmm2_align_hifi.mapped_bam
  Array[File] mapped_bam_bais = if (length(merged_bams) > 0) then merged_bam_bais else pbmm2_align_hifi.mapped_bam_bai

  call collect_outputs {
    input:
      mapped_bams = mapped_bams,
      mapped_bam_bais = mapped_bam_bais,
      deepvariant_vcfs = select_all(whatshap.phased_variants_vcf),
      pbsv_vcfs = select_all(pbsv.variants),
      log_level = log_level
  }

  call puretarget_qc {
    input:
      ref_fasta = collect_inputs.reference_fasta,
      target_bed = collect_inputs.target_bed_out,
      sample_names = collect_inputs.sample_names,
      mapped_bams = pbmm2_align_hifi.mapped_bam,
      add_memory_mb = add_memory_mb,
  }

  call pbreports_target_enrichment_v2 {
    input:
      demuxed_ccs = eid_ccs,
      target_bed = collect_inputs.target_bed_in,
      mapped_bams = pbmm2_align_hifi.mapped_bam,
      boxplots_target_order = boxplots_target_order,
      pad_bed_regions_bp = pad_bed_regions_bp,
      include_fail_reads = include_fail_reads,
      puretarget_qc_report = puretarget_qc.report,
      add_memory_mb = add_memory_mb,
      log_level = log_level
  }

  output {
    File samples_datastore = collect_outputs.datastore
    File? deepvariant_vcfs_zip = collect_outputs.deepvariant_vcfs_zip
    File? pbsv_vcfs_zip = collect_outputs.pbsv_vcfs_zip
    File mapped_bams_zip = collect_outputs.mapped_bams_zip
    File report_target_enrichment = pbreports_target_enrichment_v2.report
    #File combined_gvcf = bcftools_bcf_to_gvcf.gvcf
    File? sample_summary_csv = pbreports_target_enrichment_v2.summary_csv
    File? target_coverage_csv = pbreports_target_enrichment_v2.coverage_csv
  }

  meta {
    name: "Target Enrichment v2"
    tags: "ccs analysis deepvariant auto-analysis alpha"
  }

  parameter_meta {
    eid_ref_dataset: {
      name: "Reference Set",
      uuid: "ba3866bf-2aba-7c99-0570-0d6709174e4a"
    }
    eid_bedfile: {
      name: "Target Set",
      required: false,
      fileTypeId: "PacBio.DataSet.BedSet"
    }
    include_fail_reads: {
      name: "Include Fail Reads",
      hidden: false,
      advanced: true,
      description: "Set to ON for PureTarget libraries only. Fail reads include the median-length subread from ZMWs with at least one full-length subread. Use of fail reads increases sensitivity to detect long repeat expansions in PureTarget libraries."
    }
    call_variants: {
      name: "Perform variant calling",
      hidden: false,
      advanced: true,
      description: "If this is ON, Deep Variant and PBSV are run to make small variant and structural variants calls, respectively. Default is OFF."
    }
    mark_pcr_duplicates: {
      name: "Mark PCR duplicates",
      hidden: false,
      advanced: false
    }
    boxplots_target_order: {
      name: "Target order in boxplots",
      choices: ["bedfile", "alpha", "coord", "coverage"],
      choiceLabels: ["BED order", "Alphabetical", "Genomic coordinate", "Mean coverage"],
      description: "Sort order of targets in the report boxplots; default is to use the order they appear in the BED file",
      advanced: true
    }
    pad_bed_regions_bp: {
      name: "Padding around regions (bp)",
      description: "Adds padding on each side of regions specified in the target BED file.",
      advanced: true
    }
    max_total_chunks: {
      name: "Maximum number of parallel tasks",
      description: "Limits the number of simultaneous DeepVariant make_examples tasks, which helps ensure stable performance in SMRT Analysis.  Raising this value (or setting it to zero) allows greater parallelism."
    }
    min_reads_per_strand_all_samples: {
      hidden: true
    }
    chunk_length: {
      hidden: true
    }
    deepvariant_docker_image: {
      hidden: true,
      advanced: true,
      name: "Docker Image for DeepVariant"
    }
    deepvariant_model_file: {
      hidden: true
    }
    whatshap_docker_image: {
      hidden: true,
      advanced: true,
      name: "Docker Image for WhatsHap"
    }
    samples_datastore: {
      hidden: true,
      fileTypeId: "PacBio.FileTypes.Datastore",
      name: "Per-sample Datastore"
    }
    report_target_enrichment: {
      hidden: true,
      fileTypeId: "PacBio.FileTypes.JsonReport",
      name: "Target Enrichment Report"
    }
    combined_gvcf: {
      fileTypeId: "PacBio.FileTypes.vcf",
      name: "gVCF (all samples)"
    }
    mapped_bam: {
      fileTypeId: "PacBio.FileTypes.bam",
      hidden: false,
      igvOnly: true
    }
    mapped_bam_bai: {
      fileTypeId: "PacBio.FileTypes.bam_bai",
      hidden: false,
      igvOnly: true
    }
    pbsv_vcf: {
      fileTypeId: "PacBio.FileTypes.vcf",
      hidden: false,
      igvOnly: true
    }
    deepvariant_vcf: {
      fileTypeId: "PacBio.FileTypes.vcf",
      hidden: false,
      igvOnly: true
    }
    mapped_bams_zip: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "Sample Mapped BAMs"
    }
    pbsv_vcfs_zip: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "Sample VCFs for SVs"
    }
    deepvariant_vcfs_zip: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "Sample VCFs for small variants"
    }
    sample_summary_csv: {
      fileTypeId: "PacBio.FileTypes.csv",
      name: "Sample Summary CSV"
    }
    target_coverage_csv: {
      fileTypeId: "PacBio.FileTypes.csv",
      name: "Target Coverage By Sample CSV"
    }
  }
}
