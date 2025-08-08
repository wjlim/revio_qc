# HiFi Mapping workflow, with non-dataset inputs

version 1.0

task pbmm2_align_hifi {
  input {
    File unmapped
    File reference_fasta
    File reference_fasta_fai
    Float min_concordance = 70
    Int min_length = 50
    String? biosample_name
    String? pbmm2_overrides
    String prefix = ""
    Int add_memory_mb = 0

    # this guarantees enough memory to work with current haploid human
    # references; for other applications (such as microbes) it should be
    # lowered at the workflow level
    Int base_memory_mb = 32000

    Int nproc = 1
    String log_level = "DEBUG"
    String? tmp_dir
    String docker_smrttools
  }
  String output_prefix = if (prefix == "") then "mapped" else "${prefix}.mapped"
  command {
    set -e
    ln -s ${reference_fasta} reference.fasta
    ln -s ${reference_fasta_fai} reference.fasta.fai

    pbmm2 \
      align \
      --log-level ${log_level} \
      --alarms alarms.json \
      -j ${nproc} \
      --sort \
      --pbi \
      --unmapped \
      --preset HiFi \
      --report-json pbmm2_mapping_stats.report.json \
      --min-gap-comp-id-perc ${min_concordance} \
      --min-length ${min_length} \
      --sample "${biosample_name}" \
      ${pbmm2_overrides} \
      reference.fasta \
      ${unmapped} \
      ${output_prefix}.bam

    # find out how large the BAM is so we can allocate enough memory later
    cat <<EOF > collect_nreads.py
    from math import ceil
    from pbcore.io.align.PacBioBamIndex import PbiHeaderOnly
    try:
      pbi = PbiHeaderOnly("${output_prefix}.bam.pbi")
      pbi_size_mb = pbi.get_index_size() / (1024**2)
    except Exception as e:
      print("ERROR loading report: %s" % str(e))
      pbi_size_mb = 1000
    with open("index_size_mb.txt", "wt") as nmapped_out:
      nmapped_out.write(str(int(ceil(pbi_size_mb))))
    EOF
    python3 collect_nreads.py
  }
  Int total_mem_mb = add_memory_mb + base_memory_mb + (nproc * 256)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File mapped_bam = "${output_prefix}.bam"
    File mapped_bam_bai = "${output_prefix}.bam.bai"
    File mapped_bam_pbi = "${output_prefix}.bam.pbi"
    File report = "pbmm2_mapping_stats.report.json"
    # rounded up to nearest integer
    Int index_size_mb = read_int("index_size_mb.txt")
  }
}

task gather_bam {
  input {
    Array[File] bam_files
    String output_file_name = "mapped.bam"
    Array[Int] index_size_mb

    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
  }
  Int NPROC_MAX_MERGE = 16
  Int nproc_merge = if (nproc > NPROC_MAX_MERGE) then NPROC_MAX_MERGE else nproc
  command {
    set -e
    pbmerge \
      --num-threads ${nproc_merge} \
      --alarms alarms.json \
      -o ${output_file_name} ${sep=" " bam_files}
    samtools index ${output_file_name}
    python3 -c "open('index_size_mb.txt', 'wt').write(str(sum([int(x) for x in '${sep=" " index_size_mb}'.split()])))"
  }
  runtime {
    cpu: nproc_merge
    memory: "2GB"
  }
  output {
    File merged_bam = "${output_file_name}"
    File merged_bam_bai = "${output_file_name}.bai"
    File merged_bam_pbi = "${output_file_name}.pbi"
    File? alarms = "alarms.json"
    Int total_index_size_mb = read_int("index_size_mb.txt")
  }
}

task mapping_stats {
  input {
    File mapped_bam
    File mapped_bam_pbi
    Float min_concordance = 70
    Int index_size_mb

    Int nproc = 1
    String log_level = "INFO"
    Int add_memory_mb = 0
    String docker_smrttools
  }
  Int NPROC_MAX_INDEX = 16
  Int nproc_index = if (nproc > NPROC_MAX_INDEX) then NPROC_MAX_INDEX else nproc
  command {
    set -e
    ln -s ${mapped_bam} mapped.bam
    ln -s ${mapped_bam_pbi} mapped.bam.pbi
    python3 \
      -m pbreports.report.mapping_stats \
      --log-level ${log_level} \
      --min-concordance ${min_concordance} \
      mapped.bam mapping_stats.report.json
  }
  Int total_mem_mb = 8192 + (8 * index_size_mb) + add_memory_mb
  runtime {
    cpu: nproc_index
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "mapping_stats.report.json"
    Array[File?] plot_pngs = glob("*.png")
  }
}

task coverage_reports {
  input {
    File mapped_bam
    File mapped_bam_pbi
    File reference_fasta
    File reference_fasta_fai
    Int add_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
    String tmp_dir = "/tmp"
  }
  Int gc_boxplot_region_size = 100
  command {
    set -e

    mkdir -p tmp
    ln -s ${mapped_bam} mapped.bam
    ln -s ${mapped_bam_pbi} mapped.bam.pbi
    ln -s ${reference_fasta} reference.fasta
    ln -s ${reference_fasta_fai} reference.fasta.fai

    # generate coverage GFF
    summarize-coverage \
      --log-level ${log_level} \
      mapped.bam reference.fasta coverage.gff

    # collect region coverage binned by [GC] and dump compressed JSON
    summarize-coverage \
      --log-level ${log_level} \
      --gc-boxplot --region-size ${gc_boxplot_region_size} \
      mapped.bam reference.fasta boxplot_data.json.gz

    # create boxplot from JSON dump
    python3 -m pbreports.tasks.plot_gc_coverage \
      --log-level ${log_level} \
      -o tmp/gc_coverage_boxplot.png \
      boxplot_data.json.gz

    python3 -m pbreports.report.coverage \
      --log-level ${log_level} \
      --gc-cov-plot tmp/gc_coverage_boxplot.png \
      reference.fasta coverage.gff coverage.report.json

    rm tmp/gc_coverage_boxplot.png
  }
  Int BASE_MEM_MB = 8192
  Int total_mem_mb = BASE_MEM_MB + add_memory_mb
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "coverage.report.json"
    Array[File?] plot_pngs = glob("*.png")
    File coverage_gff = "coverage.gff"
  }
}

task target_coverage_report {
  input {
    File mapped_bam
    File mapped_bam_pbi
    File target_regions_bed

    Int add_memory_mb = 0
    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
  }
  command {
    set -e

    ln -s ${mapped_bam} mapped.bam
    ln -s ${mapped_bam_pbi} mapped.bam.pbi

    python3 -m pbreports.tasks.plot_target_coverage \
      --log-level ${log_level} \
      --ignore-error \
      mapped.bam -t ${target_regions_bed} -o target_coverage_plot.png

    python3 -m pbreports.report.target_coverage \
      --log-level ${log_level} \
      --plot-png target_coverage_plot.png \
      mapped.bam ${target_regions_bed} target_regions.report.json
  }
  # FIXME this is way too much
  Int BASE_MEM_MB = 64 * 1024
  Int total_mem_mb = BASE_MEM_MB + add_memory_mb
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "target_regions.report.json"
    Array[File?] plot_pngs = glob("*.png")
  }
}

workflow pb_hifi_mapping {
  input {
    Array[File] hifi_reads
    Array[File]? fail_reads
    File reference_fasta
    File reference_fasta_fai
    File? target_regions_bed
    Float mapping_min_concordance = 70
    Int mapping_min_length = 50
    String? mapping_biosample_name
    String? mapping_pbmm2_overrides
    Boolean include_fail_reads = false
    Int add_memory_mb = 0

    Int nproc = 1
    Int max_nchunks = -1
    String log_level = "INFO"
    String? tmp_dir
    String docker_smrttools = "642467479567.dkr.ecr.us-west-2.amazonaws.com/smrtlink-tropos-dev/smrttools:13.2.0.SNAPSHOT219443"
  }

  if (include_fail_reads) {
    Array[File] combined_reads = flatten(select_all([hifi_reads, fail_reads]))
  }

  Array[File] all_mappable_reads = select_first([combined_reads, hifi_reads])

  scatter (bam_file in all_mappable_reads) {
    call pbmm2_align_hifi as pbmm2 {
      input:
        unmapped = bam_file,
        reference_fasta = reference_fasta,
        reference_fasta_fai = reference_fasta_fai,
        min_concordance = mapping_min_concordance,
        min_length = mapping_min_length,
        biosample_name = mapping_biosample_name,
        pbmm2_overrides = mapping_pbmm2_overrides,
        add_memory_mb = add_memory_mb,
        nproc = nproc,
        log_level = log_level,
        docker_smrttools = docker_smrttools
    }
  }

  if (length(hifi_reads) > 1) {
    call gather_bam {
      input:
        bam_files = pbmm2.mapped_bam,
        nproc = nproc,
        log_level = log_level,
        docker_smrttools = docker_smrttools,
        index_size_mb = pbmm2.index_size_mb
    }
  }

  File merged_bam = select_first([gather_bam.merged_bam,
                                 select_first(pbmm2.mapped_bam)])
  File merged_bam_pbi = select_first([gather_bam.merged_bam_pbi,
                                      select_first(pbmm2.mapped_bam_pbi)])
  File merged_bam_bai = select_first([gather_bam.merged_bam_bai,
                                      select_first(pbmm2.mapped_bam_bai)])
  Int index_size_mb = select_first([gather_bam.total_index_size_mb,
                                    select_first(pbmm2.index_size_mb)])

  call mapping_stats {
    input:
      mapped_bam = merged_bam,
      mapped_bam_pbi = merged_bam_pbi,
      index_size_mb = index_size_mb,
      add_memory_mb = add_memory_mb,
      docker_smrttools = docker_smrttools,
      nproc = nproc,
      log_level = log_level,
  }

  call coverage_reports {
    input:
      mapped_bam = merged_bam,
      mapped_bam_pbi = merged_bam_pbi,
      reference_fasta = reference_fasta,
      reference_fasta_fai = reference_fasta_fai,
      add_memory_mb = add_memory_mb,
      docker_smrttools = docker_smrttools,
      nproc = nproc,
      log_level = log_level,
  }

  if (defined(target_regions_bed)) {
    call target_coverage_report {
      input:
        mapped_bam = merged_bam,
        mapped_bam_pbi = merged_bam_pbi,
        target_regions_bed = select_first([target_regions_bed]),
        docker_smrttools = docker_smrttools,
        add_memory_mb = add_memory_mb,
        log_level = log_level
    }
  }

  output {
    File mapped_bam = merged_bam
    File mapped_bam_bai = merged_bam_bai
    File report_mapping_stats = mapping_stats.report
    Array[File?] report_mapping_stats_resources = mapping_stats.plot_pngs
    File coverage_gff = coverage_reports.coverage_gff
    File report_coverage = coverage_reports.report
    Array[File?] report_coverage_resources = coverage_reports.plot_pngs
    File? report_target_coverage = target_coverage_report.report
    Array[File?]? report_target_coverage_resources = target_coverage_report.plot_pngs
  }

  meta {
    name: "HiFi Mapping"
    tags: "ccs analysis auto-analysis internal"
    apiVersion: "2.0.0"
  }

  parameter_meta {
    # Entry point datasets
    eid_ccs: {
      fileTypeId: "PacBio.DataSet.ConsensusReadSet",
      name: "HiFi Reads",
      fieldNames: ["hifi_reads", "fail_reads"]
    }
    eid_ref_dataset: {
      fileTypeId: "PacBio.DataSet.ReferenceSet",
      name: "Reference Genome",
      fieldNames: ["reference_fasta", "reference_fasta_fai"]
    }
    eid_bedfile: {
      fileTypeId: "PacBio.DataSet.BedSet",
      name: "Target Regions (optional)",
      optional: true,
      fieldNames: ["target_regions_bed"]
    }
    # Task options
    mapping_min_concordance: {
      name: "Minimum Gap-Compressed Identity (%)",
      description: "Minimum alignment identity or concordance in percent for filtering alignments to a reference genome; the gap compression counts insertion and deletion events singly instead of by base."
    }
    mapping_min_length: {
      name: "Minimum Mapped Length (bp)",
      description: "Minimum mapped read length in basepair."
    }
    mapping_biosample_name: {
      name: "Bio Sample Name of Aligned Dataset",
      description: "Populates the Bio Sample Name (read group SM tag) in the aligned BAM. If blank, uses the Bio Sample Name of the input."
    }
    mapping_pbmm2_overrides: {
      name: "Advanced pbmm2 Options",
      description: "A space-separated list of arguments to pbmm2. Not all arguments supported on the command line may be used here, and HPC settings cannot be modified."
    }
    include_fail_reads: {
      name: "Include fail reads",
      description: "Also map fail reads with sub-Q20 quality scores, if present in input dataset (Revio only)."
    }
    add_memory_mb: {
      name: "Add Task Memory (MB)",
      description: "Increasing this number allocates extra memory per task when submitting jobs to the compute backend."
    }
    # Output files
    mapped_bam: {
      fileTypeId: "PacBio.FileTypes.bam",
      hidden: false,
      igvOnly: true,
      name: "Mapped BAM"
    }
    mapped_bam_bai: {
      fileTypeId: "PacBio.FileTypes.bam_bai",
      hidden: false,
      igvOnly: true,
      name: "Mapped BAM index (.bai)"
    }
    coverage_gff: {
      fileTypeId: "PacBio.FileTypes.gff",
      hidden: false,
      name: "Coverage summary (GFF)"
    }
    report_mapping_stats: {
      hidden: true,
      fileTypeId: "PacBio.FileTypes.JsonReport",
      name: "Mapping Statistics"
    }
    report_mapping_stats_resources: {
      fileTypeId: "PacBio.FileTypes.png",
      hidden: true
    }
    report_coverage: {
      hidden: true,
      fileTypeId: "PacBio.FileTypes.JsonReport",
      name: "Coverage"
    }
    report_coverage_resources: {
      fileTypeId: "PacBio.FileTypes.png",
      hidden: true
    }
    report_target_coverage: {
      hidden: true,
      fileTypeId: "PacBio.FileTypes.JsonReport",
      name: "Target Coverage"
    }
    report_target_coverage_resources: {
      fileTypeId: "PacBio.FileTypes.png",
      hidden: true
    }
  }
}
