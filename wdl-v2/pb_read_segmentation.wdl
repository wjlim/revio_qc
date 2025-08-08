# AWS-compatible read segmentation workflow for Kinnex/MAS-Seq applications

version 1.0

task skera {
  input {
    File ccs_bam
    File adapters_fasta
    String prefix = "segmented"
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
  }
  command {
    set -e

    skera split \
      --log-level ~{log_level} \
      --alarms alarms.json \
      -j ~{nproc} \
      "~{ccs_bam}" \
      "~{adapters_fasta}" \
      "~{prefix}.consensusreadset.xml"

    # FIXME bug in C++ code
    sed -i 's/SubreadSet/ConsensusReadSet/g;' "~{prefix}.consensusreadset.xml"
  }
  # usually much less than this, but can get >500M when highly parallel
  Int total_mem_mb = base_memory_mb + 4096
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File segmented_xml = "${prefix}.consensusreadset.xml"
    File segmented_bam = "${prefix}.bam"
    File segmented_bam_pbi = "${prefix}.bam.pbi"
    File non_passing_bam = "${prefix}.non_passing.bam"
    File read_lengths_csv = "${prefix}.read_lengths.csv"
    File ligations_csv = "${prefix}.ligations.csv"
    File report = "${prefix}.summary.json"
    File? alarms = "alarms.json"
  }
}

task gather_sreads {
  input {
    Array[File] input_dataset_xml
    Array[File] segmented_xmls
    Array[File] segmented_bams
    Array[File] segmented_bams_pbi
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
  }
  command <<<
    set -e

    for BAM in ~{sep=" " segmented_bams}; do
      ln -s $BAM .
    done
    for PBI in ~{sep=" " segmented_bams_pbi}; do
      ln -s $PBI .
    done

    python3 <<EOF
    import os.path as op
    from pbcore.io import ConsensusReadSet
    input_files = "~{sep=";" input_dataset_xml}".split(";")
    ds_in = ConsensusReadSet(*input_files, skipCounts=True, skipMissing=True)
    chunk_files = "~{sep=";" segmented_xmls}".split(";")
    chunks = [ConsensusReadSet(ds, trustCounts=True, skipMissing=True)
              for ds in chunk_files]
    ds_out = chunks[0]
    for chunk in chunks[1:]:
        ds_out = ds_out.merge(chunk)
    ds_out.metadata.collections = ds_in.metadata.collections
    ds_out.name = ds_in.name + " Segmented Reads"
    ds_out.tags = "segment" if ds_in.tags == "" else ds_in.tags + ",segment"
    ds_out.supplementalResources = []
    ds_out.subdatasets = []
    for resource in ds_out.externalResources:
      resource.resourceId = op.basename(resource.resourceId)
      for resource2 in resource.externalResources:
        resource2.resourceId = op.basename(resource2.resourceId)
      for resource2 in resource.indices:
        resource2.resourceId = op.basename(resource2.resourceId)
    ds_out.newUuid(random=True)
    ds_out.write("segmented.consensusreadset.xml")
    EOF

    python3 -m pbcoretools.tasks.memory.get_dataset_size \
      --skip-counts \
      segmented.consensusreadset.xml
  >>>
  Int total_mem_mb = base_memory_mb + 1024
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File gathered = "segmented.consensusreadset.xml"
    File num_records_txt = "numrecords.txt"
  }
}

task pbreports_read_segmentation {
  input {
    File segmented_xml
    File adapters_fasta
    # This task also gathers the remaining chunked outputs
    Array[File] skera_report
    Array[File] read_lengths_csv
    Array[File] ligations_csv
    # this is required for memory allocation
    Int number_of_sreads_m
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
  }
  command {
    set -e

    python3 -m pbreports.tasks.gather_skera_reports \
      --log-level DEBUG \
      skera_summary.report.json \
      ${sep=" " skera_report}

    python3 -m pbcoretools.tasks.gather \
      --log-level DEBUG \
      segmented.read_lengths.csv ${sep=" " read_lengths_csv}
    gzip segmented.read_lengths.csv

    python3 -m pbcoretools.tasks.gather \
      --log-level DEBUG \
      segmented.ligations.csv ${sep=" " ligations_csv}

    python3 -m pbreports.report.read_segmentation \
      --log-level ${log_level} \
      `readlink -f ${segmented_xml}` \
      ${adapters_fasta} \
      skera_summary.report.json \
      segmented.read_lengths.csv.gz \
      segmented.ligations.csv \
      read_segmentation.report.json
  }
  # this is dominated by reading segmented.read_lengths.csv into a Pandas
  # dataframe, which contains 4 integers per S-read, but we use shorter types
  # internally to cut down memory overhead
  Int SCALE_FACTOR = 40
  Int total_mem_mb = base_memory_mb + 1024 + (number_of_sreads_m * SCALE_FACTOR)
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "read_segmentation.report.json"
    Array[File?] plot_pngs = glob("*.png")
  }
}

workflow pb_read_segmentation {
  input {
    Array[File] hifi_reads
    Array[File] fail_reads
    Array[File] ccs_dataset_xml
    File adapters_fasta
    Int add_memory_mb = 0

    String log_level = "INFO"
    Int nproc = 1
    # ignored
    Int max_nchunks = 1
    File? tmp_dir
    String docker_smrttools = "642467479567.dkr.ecr.us-west-2.amazonaws.com/smrtlink-tropos-dev/smrttools:13.2.0.SNAPSHOT219443"
  }

  scatter (i_chunk in range(length(hifi_reads))) {
    File chunk_bam = hifi_reads[i_chunk]
    call skera {
      input:
        ccs_bam = chunk_bam,
        adapters_fasta = adapters_fasta,
        nproc = nproc,
        base_memory_mb = add_memory_mb,
        log_level = log_level,
        docker_smrttools = docker_smrttools,
        prefix = "segmented-${i_chunk}",
    }
  }

  call gather_sreads {
    input:
      segmented_xmls = skera.segmented_xml,
      segmented_bams = skera.segmented_bam,
      segmented_bams_pbi = skera.segmented_bam_pbi,
      input_dataset_xml = ccs_dataset_xml,
      base_memory_mb = add_memory_mb,
      log_level = log_level,
      docker_smrttools = docker_smrttools,
  }
  Int number_of_sreads = read_int(gather_sreads.num_records_txt)
  Int number_of_sreads_m = number_of_sreads / 1048576

  call pbreports_read_segmentation {
    input:
      segmented_xml = gather_sreads.gathered,
      adapters_fasta = adapters_fasta,
      skera_report = skera.report,
      read_lengths_csv = skera.read_lengths_csv,
      ligations_csv = skera.ligations_csv,
      number_of_sreads_m = number_of_sreads_m,
      base_memory_mb = add_memory_mb,
      log_level = log_level,
      docker_smrttools = docker_smrttools,
  }

  Array[File] resources_out = flatten([skera.segmented_bam,
                                       skera.segmented_bam_pbi])
  output {
    File dataset_segmented_reads = gather_sreads.gathered
    Array[File] dataset_segmented_reads_resources = resources_out
    Array[File] segmented_reads_bam = skera.segmented_bam
    Array[File] non_passing_bam = skera.non_passing_bam
    File report_read_segmentation = pbreports_read_segmentation.report
    Array[File?] report_read_segmentation_resources = pbreports_read_segmentation.plot_pngs
  }

  meta {
    name: "Read Segmentation"
    tags: "ccs isoseq auto-analysis internal"
    apiVersion: "2.0.0"
  }

  parameter_meta {
    eid_ccs: {
      fileTypeId: "PacBio.DataSet.ConsensusReadSet",
      name: "HiFi Reads",
      fieldNames: ["hifi_reads", "fail_reads", "ccs_dataset_xml"]
    }
    eid_barcode: {
      fileTypeId: "PacBio.DataSet.BarcodeSet",
      name: "Segmentation Adapter Set",
      fieldNames: ["adapters_fasta"]
    }
    add_memory_mb: {
      name: "Add Task Memory (MB)",
      description: "Increasing this number allocates extra memory per task when submitting jobs to the compute backend."
    }
    segmented_reads: {
      fileTypeId: "PacBio.DataSet.ConsensusReadSet",
      name: "Segmented Reads"
    }
    segmented_reads_bam: {
      fileTypeId: "PacBio.FileTypes.bam",
      name: "Segmented Reads, passing, unaligned"
    }
    non_passing_bam: {
      fileTypeId: "PacBio.FileTypes.bam",
      name: "Non-passing reads, unaligned"
    }
    report_read_segmentation: {
      fileTypeId: "PacBio.FileTypes.JsonReport",
      hidden: true
    }
    report_read_segmentation_resources: {
      fileTypeId: "PacBio.FileTypes.png",
      hidden: true
    }
  }
}
