# Parallelized Iso-Seq 3 workflow with optional minimap2 alignment

version 1.0

import "tasks/pbmm2.wdl" as mapping
import "tasks/memory.wdl" as memory
import "pb_sc_isoseq.wdl"

# Inspect the input dataset to determine whether it has been demultiplexed
# already (this is assumed to include 3' and 5' primers), and if so write
# the datastore and dataset files equivalent to lima output.  This assumes
# that datasets have gone through the "garden path" demultiplexing workflow
# that produces split BAM files.
task setup_inputs {
  input {
    File ccsxml
    File primers_xml
    File? reference_xml
    Int memory_gb
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  String ofn = "sanitized.consensusreadset.xml"
  command <<<
    python3 <<EOF
    import subprocess
    import os.path as op
    import sys
    import pysam
    from pbcore.io import ConsensusReadSet, BarcodeSet, ReferenceSet
    from pbcore.io.dataset.DataSetMembers import SupplementalResources
    from pbcommand.models.common import DataStoreFile, DataStore, PacBioAlarm, FileTypes
    if "~{reference_xml}" != "":
      ref = ReferenceSet(op.realpath("~{reference_xml}"), strict=True)
      if "pacbio" in ref.tags and "gencode" in ref.tags:
        with open("pacbio_reference.txt", mode="wt") as txt_out:
          txt_out.write(str(ref.tags))
    bc = BarcodeSet(op.realpath("~{primers_xml}"), strict=True)
    is_multiplexed_primers = len(bc) > 2
    ds = ConsensusReadSet(op.realpath("~{ccsxml}"), strict=True)
    if len(ds.externalResources) == 0:
      PacBioAlarm.dump_error(
        "alarms.json",
        "EmptyDatasetError",
        "The input ConsensusReadSet does not contain any BAM files, please select a valid PacBio dataset with a non-zero read count.",
        "The input ConsensusReadSet does not contain any BAM files, please select a valid PacBio dataset with a non-zero read count.",
        "EmptyDatasetError",
        "ERROR")
      sys.exit(1)
    else:
      sample_names = set([rg.SampleName for rg in ds.readGroupTable])
      # if a dataset consists of a single BAM file, and the cDNA primers
      # aren't multiplexed, then the input BioSample is passed through
      if (len(sample_names) == 1 and sample_names != {"UnnamedSample"} and
          not is_multiplexed_primers):
        print("Single-sample experiment, will preserve input BioSample name")
        with open("biosample.txt", "wt") as biosample_txt:
          biosample_txt.write(list(sample_names)[0])
    # remove supplemental BAM file resources containing reads discarded by
    # lima or skera, otherwise they will confuse downstream reporting. also
    # remove subreads BAM to workaround BFX-375
    k = 0
    new_supplemental = SupplementalResources()
    for resource in ds.supplementalResources:
        if (resource.metaType == FileTypes.BAM_CCS.file_type_id or
            resource.metaType == FileTypes.BAM_SUB.file_type_id):
            continue
        else:
            new_supplemental.addResources([resource])
    ds.supplementalResources = new_supplemental
    ds.write("~{ofn}")
    EOF
  >>>
  Int total_mem_mb = base_memory_mb + 1024 * (memory_gb + 1)
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File reads = "${ofn}"
    File? alarms = "alarms.json"
    File? pacbio_reference_txt = "pacbio_reference.txt"
    File? biosample_txt = "biosample.txt"
  }
}

task lima_isoseq {
  input {
    File reads
    File barcodes
    Boolean preserve_biosample_names
    Int base_memory_mb = 0

    Int nproc
    String log_level = "INFO"
  }
  String ofn = "fl_transcripts.consensusreadset.xml"
  String summary = "fl_transcripts.lima.summary"
  String guesses = "fl_transcripts.lima.guess"
  command {
    set -e
    lima \
      -j ${nproc} \
      --log-level ${log_level} \
      --log-file lima-isoseq.log \
      --isoseq \
      --peek-guess \
      --ignore-biosamples \
      ${true="" false="--overwrite-biosample-names" preserve_biosample_names} \
      --alarms alarms.json \
      --dump-removed \
      `readlink -f ${reads}` \
      `readlink -f ${barcodes}` \
      ${ofn}
    ln -s ${summary} ${summary}.txt || echo "ERROR: ${summary} not found"
    ln -s ${guesses} ${guesses}.txt || echo "ERROR: ${guesses} not found"
  }
  # in practice it is usually even lower than this
  Int total_mem_mb = base_memory_mb + 4096
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File barcoded = "${ofn}"
    Array[File] datasets = glob("fl_transcripts.*3p*.consensusreadset.xml")
    File summary_txt = "${summary}.txt"
    File? infer_log = "${guesses}.txt"
  }
}

task isoseq_refine {
  input {
    File fl_ccs
    File barcodes
    Boolean require_polya = true
    Boolean single_sample = false
    Int base_memory_mb = 0

    Int nproc
    String log_level = "INFO"
  }

  command {
    set -e

    isoseq \
      refine \
      --log-level ${log_level} \
      -j ${nproc} \
      --alarms alarms.json \
      ${true="--require-polya" false="" require_polya} \
      `readlink -f ${fl_ccs}` \
      `readlink -f ${barcodes}` \
      flnc.consensusreadset.xml \
      flnc.filter_summary.json \
      flnc.report.csv

    python3 -m pbcoretools.tasks.isoseq.collect_files \
      flnc.bam \
      --flnc-bam flnc.bam \
      --flnc-report flnc.report.csv \
      ${true="--single-sample" false="" single_sample} \
      --datastore isoseq_refine.datastore.json
  }
  Int total_mem_mb = 4096 + base_memory_mb
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File flnc_ccs = "flnc.consensusreadset.xml"
    File flnc_bam = "flnc.bam"
    File flnc_bam_pbi = "flnc.bam.pbi"
    #File report_csv = "flnc.report.csv"
    File datastore = "isoseq_refine.datastore.json"
    File report_filter_summary = "flnc.filter_summary.json"
  }
}

task isoseq_cluster2 {
  input {
    File flnc_ccs
    # XXX unused?
    File barcodeset
    Int n_flnc_reads
    Int base_memory_mb = 0
    String prefix

    Int nproc
    String log_level = "INFO"
  }

  command {
    set -e
    dataset consolidate \
      `readlink -f ${flnc_ccs}` \
      flnc.bam flnc.consensusreadset.xml
    isoseq \
      cluster2 \
      --alarms alarms.json \
      --log-level ${log_level} \
      --log-file isoseq_cluster2.log \
      -j ${nproc} \
      flnc.bam \
      ${prefix}transcripts.bam
    python3 -m pbreports.tasks.isoseq_summarize \
      --log-level ${log_level} \
      ${prefix}transcripts.cluster_report.csv \
      ${prefix}transcripts.bam \
      `readlink -f ${flnc_ccs}` \
      --csv-out ${prefix}transcripts.fl_counts.csv
  }
  Int CORE_MEM_MB = 16384
  Int MEM_MB_PER_CORE = 256
  # according to Armin: "Roughly, for every 1M HiFi reads, you need 2GB memory"
  # note that there is also a dependency on nproc
  Int total_mem_kb = (1024 * (CORE_MEM_MB + base_memory_mb + (nproc * MEM_MB_PER_CORE))) + (n_flnc_reads * 2)
  runtime {
    cpu: nproc
    memory: "${total_mem_kb}KB"
  }
  output {
    File transcripts_bam = "${prefix}transcripts.bam"
    File transcripts_bam_pbi = "${prefix}transcripts.bam.pbi"
    File report_csv = "${prefix}transcripts.cluster_report.csv"
    File summary_csv = "${prefix}transcripts.fl_counts.csv"
  }
}

task bam2fasta_transcripts {
  input {
    File transcripts
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    bam2fasta \
      --num-threads ${nproc} \
      --alarms alarms.json \
      --allow-exceptions-passthrough \
      --with-biosample-prefix \
      -u --output transcripts \
      `readlink -f ${transcripts}`
  }
  Int total_mem_mb = base_memory_mb + 2048
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File transcripts_fasta = "transcripts.fasta"
  }
}

task isoseq_collapse {
  input {
    File mapped_bam
    File mapped_bam_bai
    File flnc_ccs
    Int base_memory_mb = 0

    Float min_aln_coverage = 0.99
    Float min_aln_identity = 0.95
    Int max_fuzzy_junction = 5

    Int nproc
    String log_level = "INFO"
  }
  command <<<
    set -e
    ln -s "~{mapped_bam}" mapped.bam
    ln -s "~{mapped_bam_bai}" mapped.bam.bai
    isoseq collapse \
      --log-level ~{log_level} \
      --alarms alarms.json \
      -j ~{nproc} \
      --do-not-collapse-extra-5exons \
      --min-aln-coverage ~{min_aln_coverage} \
      --min-aln-identity ~{min_aln_identity} \
      --max-fuzzy-junction ~{max_fuzzy_junction} \
      mapped.bam \
      $(readlink -f ~{flnc_ccs}) \
      collapse_isoforms.gff
  >>>
  Int total_mem_mb = base_memory_mb + 16384 + (256 * nproc)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File fasta = "collapse_isoforms.fasta"  # CCSONLY transcripts do not contain QVs
    File gff = "collapse_isoforms.gff"
    File abundance_txt = "collapse_isoforms.abundance.txt"
    File flnc_counts_txt = "collapse_isoforms.flnc_count.txt"
    File groups_txt = "collapse_isoforms.group.txt"
    File readstat = "collapse_isoforms.read_stat.txt"
    File report = "collapse_isoforms.report.json"
  }
}

task consolidate_transcripts {
  input {
    File transcripts_in
    File input_reads
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    set -e
    python3 -m pbcoretools.tasks.isoseq.consolidate_transcripts \
      --log-level ${log_level} \
      `readlink -f ${input_reads}` \
      ${transcripts_in} \
      combined.transcriptset.xml \
      resources.hq.json
    dataset \
      --log-level ${log_level} \
      absolutize \
      combined.transcriptset.xml
  }
  # again 4GB is probably an overestimate, since transcripts will never be
  # anywhere near as numerous as sequencing reads
  Int total_mem_mb = base_memory_mb + 4096
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File transcripts = "combined.transcriptset.xml"
  }
}

# This is an appalling bit of glue code necessary to integrate this workflow
# with SMRT Link
task collect_cluster_outputs {
  input {
    File sample_bam
    File cluster_report_csv
    File barcode_overview_report
    File hq_fasta
    File? hq_aln_bam
    File? hq_aln_bai
    File? collapse_fasta
    File? collapse_gff
    File? collapse_group
    File? collapse_abundance
    File? collapse_readstat
    File? classification_txt
    File? junctions_txt
    File? transcripts_gff
    File? filtered_classification_txt
    File? filtered_junctions_txt
    File? filtered_transcripts_gff
    Boolean single_sample = false
    Boolean all_samples = false
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    python3 -m pbcoretools.tasks.isoseq.collect_files \
      --log-level ${log_level} \
      ${sample_bam} \
      --cluster-report-csv ${cluster_report_csv} \
      --barcode-overview-report ${barcode_overview_report} \
      --hq-fasta ${hq_fasta} \
      ${"--hq-aln-bam " + hq_aln_bam} \
      ${"--hq-aln-bai " + hq_aln_bai} \
      ${"--collapse-fasta " + collapse_fasta} \
      ${"--collapse-gff " + collapse_gff} \
      ${"--collapse-group " + collapse_group} \
      ${"--collapse-abundance " + collapse_abundance} \
      ${"--collapse-readstat " + collapse_readstat} \
      ${"--classification-txt " + classification_txt} \
      ${"--junctions-txt " + junctions_txt} \
      ${"--transcripts-gff " + transcripts_gff} \
      ${"--filtered-classification-txt " + filtered_classification_txt} \
      ${"--filtered-junctions-txt " + filtered_junctions_txt} \
      ${"--filtered-transcripts-gff " + filtered_transcripts_gff} \
      ${true="--all-samples" false="" all_samples} \
      ${true="--single-sample" false="" single_sample} \
      --datastore isoseq_cluster.datastore.json
  }
  Int total_mem_mb = base_memory_mb + 2048
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File datastore = "isoseq_cluster.datastore.json"
  }
}

# FIXME this is an awful python mushroom cap that should be pushed into the
# C++ layer whenever we have time
task demux_files {
  input {
    File flnc_ccs
    File? cluster_csv
    File? transcripts
    File? read_stats
    File? collapse_fasta
    String? datastore_prefix
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    python3 -m pbcoretools.tasks.isoseq.joint_demux \
      --log-level ${log_level} \
      ${flnc_ccs} \
      ${"--cluster-csv " + cluster_csv} \
      ${"--transcripts " + transcripts} \
      ${"--collapse-fasta " + collapse_fasta} \
      ${"--read-stats " + read_stats} \
      ${"--datastore-prefix " + datastore_prefix}
  }
  # FIXME This is absurdly high for a task that just rearranges files, but
  # the BAM index files have a large memory overhead
  Int total_mem_mb = base_memory_mb + 32768
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    Array[File] datastores = glob("*.datastore.json")
  }
}

task pbreports_isoseq_primers {
  input {
    File barcoded
    Array[File] report_filter_summary
    Array[File] flnc_ccs
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    set -e

    dataset \
      --log-level DEBUG \
      --strict \
      create \
      --trustCounts \
      flnc_ccs_all_samples.consensusreadset.xml \
      ${sep=" " flnc_ccs}

    python3 -m pbcoretools.tasks.gather \
      flnc_summary_all_samples.report.json \
      ${sep=" " report_filter_summary}

    python3 -m pbreports.report.isoseq_primers \
      --log-level ${log_level} \
      --log-file pbreports.log \
      -o isoseq_primers.report.json \
      `readlink -f ${barcoded}` \
       flnc_summary_all_samples.report.json \
      flnc_ccs_all_samples.consensusreadset.xml
  }
  Int total_mem_mb = base_memory_mb + 8192 * 4
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "isoseq_primers.report.json"
    Array[File?] plot_pngs = glob("*.png")
    File all_flnc_ccs = "flnc_ccs_all_samples.consensusreadset.xml"
  }
}

task pbreports_isoseq {
  input {
    Array[File] transcript_bams
    Array[File] transcript_bam_pbis
    # these are optional for a reason, see comment in main workflow body
    File? cluster_csv
    File? flnc_ccs
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }

  command <<<
    set -e
    for bam in ~{sep=" " transcript_bams}; do
      ln -s ${bam}
    done
    for pbi in ~{sep=" " transcript_bam_pbis}; do
      ln -s ${pbi}
    done
    dataset --skipCounts create \
      --type TranscriptSet \
      transcripts.transcriptset.xml \
      *.bam
    python3 -m pbreports.report.isoseq \
      --log-level ~{log_level} \
      transcripts.transcriptset.xml \
      isoseq.report.json \
      ~{"--cluster-csv " + cluster_csv} \
      ~{"--flnc-ccs " + flnc_ccs}
  >>>
  # being super paranoid here
  Int total_mem_mb = base_memory_mb + 16384
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "isoseq.report.json"
    Array[File?] plot_pngs = glob("*.png")
  }
}

task pbreports_isoseq_pigeon_sample {
  input {
    File mapped_bam
    File report_mapping_stats
    File report_pigeon_classify
    File report_pigeon_filter
    File pigeon_classification
    File pigeon_classification_filtered
    File pigeon_saturation_txt
    Boolean is_multisample

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    set -e
    python3 -m pbreports.report.isoseq_pigeon_sample \
      --log-level ${log_level} \
      --log-file pbreports.log \
      -o isoseq_pigeon_sample.report.json \
      ${true="--multisample" false="" is_multisample} \
      ${report_mapping_stats} \
      ${report_pigeon_classify} \
      ${report_pigeon_filter} \
      ${pigeon_classification} \
      ${pigeon_classification_filtered} \
      ${pigeon_saturation_txt} \
      ${mapped_bam}
    tar czf isoseq_pigeon_sample.tar.gz isoseq_pigeon_sample.report.json *.png
  }
  runtime {
    cpu: 1
    memory: "512MB"
  }
  output {
    File report = "isoseq_pigeon_sample.report.json"
    File report_tgz = "isoseq_pigeon_sample.tar.gz"
    Array[File?] plot_pngs = glob("*.png")
  }
}

task pbreports_isoseq_mapping {
  input {
    Array[File] collapse_fasta_or_fastq
    Array[File] collapse_report_json
    File? read_stats
    File? flnc_ccs
    Array[File] sample_reports_tgz
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    set -e
    python3 -m pbcoretools.tasks.gather \
      collapsed_isoforms.fasta \
      ${sep=" " collapse_fasta_or_fastq}
    python3 -m pbcoretools.tasks.gather \
      all_samples_collapse.report.json \
      ${sep=" " collapse_report_json}
    python3 -m pbreports.tasks.gather_isoseq_pigeon_sample_reports \
      --log-level ${log_level} \
      --log-file gather_samples.log \
      -o isoseq_pigeon_all_samples.report.json \
      ${sep=" " sample_reports_tgz}
    python3 -m pbreports.report.isoseq_mapping \
      --log-level ${log_level} \
      collapsed_isoforms.fasta \
      --collapse-report all_samples_collapse.report.json \
      ${"--read-stats " + read_stats} \
      ${"--flnc-ccs " + flnc_ccs} \
      --samples-report isoseq_pigeon_all_samples.report.json \
      --report-json isoseq_mapping.report.json
  }
  Int total_mem_mb = base_memory_mb + 24576
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "isoseq_mapping.report.json"
    Array[File?] plot_pngs = glob("*.png")
    File? abundance = "collapse_isoforms.fl_count.txt"
  }
}

workflow pb_isoseq {
  input {
    File eid_ccs
    File eid_barcode
    File? eid_ref_dataset

    # main window options
    Boolean cluster_separately = false

    # hidden
    Boolean run_clustering = true

    # Options exposed in smrtlink:
    Int filter_min_qv = 20
    String dataset_filters = ""
    Boolean refine_require_polya = true
    Int mapping_min_length = 50
    Float mapping_min_concordance = 95
    Float mapping_min_coverage = 99
    String? mapping_pbmm2_overrides
    Int isocollapse_max_fuzzy_junction = 5
    String pigeon_filter_overrides = ""
    Int add_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    # this is completely ignored now
    Int max_nchunks = 0
    String? tmp_dir
  }

  call memory.get_input_sizes {
    input:
      bam_dataset = eid_ccs,
      fasta_dataset = eid_ref_dataset
  }

  call setup_inputs {
    input:
      ccsxml = eid_ccs,
      primers_xml = eid_barcode,
      reference_xml = eid_ref_dataset,
      memory_gb = get_input_sizes.index_memory_gb,
      base_memory_mb = add_memory_mb,
      log_level = log_level
  }

  Boolean is_pacbio_reference = defined(setup_inputs.pacbio_reference_txt)
  Boolean preserve_biosample_names = defined(setup_inputs.biosample_txt)

  call lima_isoseq {
    input:
      reads = setup_inputs.reads,
      barcodes = eid_barcode,
      preserve_biosample_names = preserve_biosample_names,
      base_memory_mb = add_memory_mb,
      nproc = nproc
  }

  # the behavior of the clustering and mapping steps is very different when
  # there are multiple samples
  Boolean is_single_sample = length(lima_isoseq.datasets) == 1

  scatter (sample in lima_isoseq.datasets) {
    call isoseq_refine {
      input:
        fl_ccs = sample,
        barcodes = eid_barcode,
        require_polya = refine_require_polya,
        base_memory_mb = add_memory_mb,
        nproc = nproc,
        single_sample = is_single_sample
    }
  }

  call pbreports_isoseq_primers {
    input:
      barcoded = lima_isoseq.barcoded,
      report_filter_summary = isoseq_refine.report_filter_summary,
      flnc_ccs = isoseq_refine.flnc_ccs,
      base_memory_mb = add_memory_mb
  }

  if (run_clustering) {

    # We can do clustering either separately (e.g. for separate species) or
    # jointly (e.g. tissue samples).  If the latter, we use the merged FLNC
    # CCS output that was used as input for the "isoseq_primers" report
    if (cluster_separately) {
      Array[File] cluster_samples_1 = isoseq_refine.flnc_ccs
    } # there is no 'else'
    if (!cluster_separately) {
      Array[File] cluster_samples_2 = [pbreports_isoseq_primers.all_flnc_ccs]
    }
    # in this scope, both _1 and _2 become Array[File]?
    Array[File] cluster_samples = select_first([cluster_samples_1,
                                                cluster_samples_2])

    scatter (idx in range(length(cluster_samples))) {
      File flnc_ccs = cluster_samples[idx]
      String prefix = "sample${idx}."

      # we need the number of FLNC reads for memory allocation
      call memory.get_input_sizes as get_flnc_size {
        input:
          bam_dataset = flnc_ccs
      }

      call isoseq_cluster2 {
        input:
          flnc_ccs = flnc_ccs,
          barcodeset = eid_barcode,
          n_flnc_reads = get_flnc_size.bam_size,
          prefix = prefix,
          base_memory_mb = add_memory_mb,
          nproc = nproc
      }

      call bam2fasta_transcripts {
        input:
          transcripts = isoseq_cluster2.transcripts_bam,
          base_memory_mb = add_memory_mb,
          nproc = nproc
      }

      call consolidate_transcripts {
        input:
          transcripts_in = isoseq_cluster2.transcripts_bam,
          input_reads = setup_inputs.reads,
          base_memory_mb = add_memory_mb,
      }

      # Optional mapping if reference is defined
      if (defined(eid_ref_dataset)) {
        File reference = select_first([eid_ref_dataset])
        Int genome_length_mb = select_first([get_input_sizes.genome_length_mb])

        call mapping.pbmm2_align {
          input:
            unmapped = consolidate_transcripts.transcripts,
            reference = reference,
            aln_ext = ".bam",
            min_concordance = mapping_min_concordance,
            min_length = mapping_min_length,
            pbmm2_overrides = mapping_pbmm2_overrides,
            genome_length_mb = genome_length_mb,
            mem_scale_factor = 6,
            base_memory_mb = add_memory_mb,
            preset_mode = "ISOSEQ",
            nproc = nproc
        }

        call isoseq_collapse {
          input:
            mapped_bam = select_first([pbmm2_align.mapped_bam]),
            mapped_bam_bai = select_first([pbmm2_align.mapped_bam_bai]),
            flnc_ccs = flnc_ccs,
            max_fuzzy_junction = isocollapse_max_fuzzy_junction,
            min_aln_identity = mapping_min_concordance / 100.0,
            min_aln_coverage = mapping_min_coverage / 100.0,
            base_memory_mb = add_memory_mb,
            nproc = nproc,
            log_level = log_level
        }

        if (is_pacbio_reference) {
          Int number_of_sreads_m = get_flnc_size.bam_size / 1000000
          call pb_sc_isoseq.pigeon {
            input:
              gff_in = isoseq_collapse.gff,
              abundance = isoseq_collapse.flnc_counts_txt,
              reference = reference,
              transcripts_fasta = bam2fasta_transcripts.transcripts_fasta,
              groups = isoseq_collapse.groups_txt,
              prefix = "isoseq",
              number_of_sreads_m = number_of_sreads_m,
              base_memory_mb = add_memory_mb,
              filter_overrides = pigeon_filter_overrides,
              run_make_seurat = false,
              pigeon_report_exclude_singletons = true,  # see IA-457
              nproc = nproc,
              log_level = log_level
          }

          Boolean is_multisample = !(cluster_separately || is_single_sample)
          call pbreports_isoseq_pigeon_sample {
            input:
              mapped_bam = select_first([pbmm2_align.mapped_bam]),
              report_mapping_stats = pbmm2_align.report,
              report_pigeon_classify = pigeon.report_classify,
              report_pigeon_filter = pigeon.report_filter,
              pigeon_classification = pigeon.classification_txt,
              pigeon_classification_filtered = pigeon.classification_filtered_txt,
              pigeon_saturation_txt = pigeon.saturation_txt,
              is_multisample = is_multisample,
              log_level = log_level
          }
        }
      }

      call collect_cluster_outputs {
        input:
          sample_bam = flnc_ccs,
          cluster_report_csv = isoseq_cluster2.report_csv,
          barcode_overview_report = isoseq_cluster2.summary_csv,
          hq_fasta = bam2fasta_transcripts.transcripts_fasta,
          hq_aln_bam = pbmm2_align.mapped_bam,
          hq_aln_bai = pbmm2_align.mapped_bam_bai,
          collapse_fasta = isoseq_collapse.fasta,
          collapse_gff = isoseq_collapse.gff,
          collapse_group = isoseq_collapse.groups_txt,
          collapse_abundance = isoseq_collapse.flnc_counts_txt,
          collapse_readstat = isoseq_collapse.readstat,
          classification_txt = pigeon.classification_txt,
          junctions_txt = pigeon.junctions_txt,
          transcripts_gff = pigeon.sorted_transcripts_gff,
          filtered_classification_txt = pigeon.classification_filtered_txt,
          filtered_junctions_txt = pigeon.junctions_filtered_txt,
          filtered_transcripts_gff = pigeon.filtered_gff,
          single_sample = is_single_sample,
          all_samples = !cluster_separately,
          base_memory_mb = add_memory_mb
      }
    }

    # This report behaves differently when the cluster report CSV and FLNC
    # CCS files are given as input - we only want that behavior in joint
    # clustering experiments.  We also need to "demux" the outputs again,
    # which unfortunately requires yet another python task
    Boolean is_joint_clustering = !(cluster_separately || is_single_sample)
    if (is_joint_clustering) {
      File cluster_csv_file = isoseq_cluster2.report_csv[0]
      File flnc_ccs_file = pbreports_isoseq_primers.all_flnc_ccs

      call demux_files as demux_cluster_files {
        input:
          flnc_ccs = flnc_ccs_file,
          cluster_csv = cluster_csv_file,
          transcripts = isoseq_cluster2.transcripts_bam[0],
          datastore_prefix = "cluster_files",
          base_memory_mb = add_memory_mb,
          log_level = log_level
      }
    }
    call pbreports_isoseq {
      input:
        transcript_bams = isoseq_cluster2.transcripts_bam,
        transcript_bam_pbis = isoseq_cluster2.transcripts_bam_pbi,
        cluster_csv = cluster_csv_file,
        flnc_ccs = flnc_ccs_file,
        base_memory_mb = add_memory_mb,
        log_level = log_level
    }

    if (defined(eid_ref_dataset)) {
      if (is_joint_clustering) {
        File read_stats_file = select_first(isoseq_collapse.readstat)

        call demux_files as demux_collapse_files {
          input:
            flnc_ccs = pbreports_isoseq_primers.all_flnc_ccs,
            read_stats = read_stats_file,
            collapse_fasta = isoseq_collapse.fasta[0],
            datastore_prefix = "collapse_files",
            base_memory_mb = add_memory_mb,
            log_level = log_level
        }
      }
      call pbreports_isoseq_mapping {
        input:
          collapse_fasta_or_fastq = select_all(isoseq_collapse.fasta),
          collapse_report_json = select_all(isoseq_collapse.report),
          read_stats = read_stats_file,
          flnc_ccs = flnc_ccs_file,
          sample_reports_tgz = select_all(pbreports_isoseq_pigeon_sample.report_tgz),
          base_memory_mb = add_memory_mb,
          log_level = log_level
      }
    }
  }

  output {
    File report_isoseq_primers = pbreports_isoseq_primers.report
    File? report_isoseq = pbreports_isoseq.report
    # this has the per-sample FLNC BAM and report CSVs
    Array[File] datastore_refine = isoseq_refine.datastore
    # everything else per-sample
    Array[File]? datastore_cluster = collect_cluster_outputs.datastore
    Array[File]? datastore_demux_cluster = demux_cluster_files.datastores
    Array[File]? datastore_demux_collapse = demux_collapse_files.datastores
    File? report_isoseq_mapping = pbreports_isoseq_mapping.report
    File? collapse_abundance_joint = pbreports_isoseq_mapping.abundance
    #File? lima_summary = lima_isoseq.summary_txt
    #File? lima_infer_log = lima_isoseq.infer_log
    Array[File?]? pigeon_summary_txt = pigeon.summary_txt
    Array[File?]? pigeon_filter_summary_txt = pigeon.filter_summary_txt
    Array[File?]? pigeon_saturation_txt = pigeon.saturation_txt
    # this is specified as plain JSON to avoid GUI display
    Array[File?]? pigeon_filter_report = pigeon.report_filter
  }

  meta {
    name: "Iso-Seq Analysis"
    description: "Iso-Seq Analysis starting from HiFi reads"
    tags: "ccs isoseq analysis auto-analysis"
  }

  parameter_meta {
    eid_barcode: {
      name: "Primer Set",
      uuid: "2d7ba578-6a5e-92dc-f8af-26af59617086"
    }
    cluster_separately: {
      name: "Cluster of Barcoded Samples",
      description: "Determines whether all FLNC reads will be pooled for clustering, then demultiplexed based on pooled result.  Does not apply to non-barcoded samples.",
      advanced: false,
      style: "menu",
      choiceLabels: ["Cluster reads separately", "Pool reads and cluster together"]
    }
    pigeon_filter_overrides: {
      name: "Advanced pigeon filter options",
      advanced: true,
      hidden: false
    }
    run_clustering: {
      name: "Run clustering",
      hidden: true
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
    pigeon_saturation_txt: {
      name: "Pigeon saturation",
      fileTypeId: "PacBio.FileTypes.txt"
    }
  }
}
