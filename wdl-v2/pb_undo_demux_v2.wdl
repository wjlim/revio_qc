# AWS-compatible workflow for Undo Demultiplexing

version 1.0

task lima_undo {
  input {
    Array[File] hifi_reads
    Array[File] fail_reads
    Array[File] dataset_xmls
    Array[File] unbarcoded_reads
    String prefix
    Int add_memory_mb = 0

    String log_level = "INFO"
    Int nproc = 1
    String docker_smrttools
  }
  String INPUT_XML = "input.consensusreadset.xml"
  String OUTPUT_XML = "${prefix}.consensusreadset.xml"
  Int BASE_MEM_MB = 8192
  Int TOTAL_MEM_MB = BASE_MEM_MB + add_memory_mb
  command {
    set -e

    # Reconstruct something similar to the input dataset(s), with hifi and
    # fail reads BAMs in the appropriate places.  Because lima does not care
    # about the index file or need to know dataset size in advance, we can
    # skip dealing with .pbi files or computing dataset metadata attributes
    cat <<EOF > create_input_dataset.py
    import logging
    import copy
    import uuid
    from pbcore.io import ConsensusReadSet
    from pbcore.io.dataset import ExternalResources, SupplementalResources
    from pbcommand.models.common import FileTypes
    logging.basicConfig(level=logging.DEBUG)
    hifi_bams = "${sep=";" hifi_reads}".split(";")
    fail_bams = "${sep=";" fail_reads}".split(";")
    xml_files = "${sep=";" dataset_xmls}".split(";")
    unbc_bams = "${sep=";" unbarcoded_reads}".split(";")
    ds_in = ConsensusReadSet(*xml_files,
                             skipMissing=True,
                             strict=False,
                             trustCounts=True)
    template_resource = ds_in.externalResources[0]
    template_resource.removeChildren("ExternalResources")
    template_resource.removeChildren("FileIndices")
    ds_in.externalResources = ExternalResources()
    ds_in.supplementalResources = SupplementalResources()
    for bam_file in hifi_bams:
      resource = copy.deepcopy(template_resource)
      resource.uniqueId = str(uuid.uuid4())
      resource.resourceId = bam_file
      ds_in.addExternalResources([resource], updateCount=False)
    for bam_file in fail_bams:
      resource = copy.deepcopy(template_resource)
      resource.uniqueId = str(uuid.uuid4())
      resource.metaType = FileTypes.BAM_CCS_FAILED.file_type_id
      resource.resourceId = bam_file
      ds_in.addSupplementalResources([resource])
    for bam_file in unbc_bams:
      resource = copy.deepcopy(template_resource)
      resource.uniqueId = str(uuid.uuid4())
      resource.metaType = FileTypes.BAM_CCS_UNASSIGNED.file_type_id
      resource.resourceId = bam_file
      ds_in.addSupplementalResources([resource])
    ds_in.write("${INPUT_XML}")
    EOF
    python3 create_input_dataset.py

    lima-undo \
      --log-level ${log_level} \
      --num-threads ${nproc} --alarms alarms.json \
      ${INPUT_XML} ${OUTPUT_XML}

    # remove reference to the old unassigned reads BAM
    python3 <<EOF
    import logging
    from pbcore.io.dataset.DataSetMembers import SupplementalResources
    from pbcore.io import ConsensusReadSet
    logging.basicConfig(level=logging.DEBUG)
    ds = ConsensusReadSet("${OUTPUT_XML}", trustCounts=True)
    k = 0
    new_supplemental = SupplementalResources()
    for resource in ds.supplementalResources:
        if (resource.resourceId.endswith("unassigned.bam") or
            resource.resourceId.endswith("unbarcoded.bam")):
            continue
        else:
            new_supplemental.addResources([resource])
    ds.supplementalResources = new_supplemental
    ds.newUuid(random=True)
    ds.write("${OUTPUT_XML}")
    EOF

    python3 -m pbreports.report.ccs2 \
      --log-level ${log_level} \
      ${OUTPUT_XML} ccs.report.json
  }
  runtime {
    cpu: nproc
    memory: "${TOTAL_MEM_MB}MB"
  }
  output {
    File dataset_undemuxed = "${OUTPUT_XML}"
    Array[File?] dataset_undemuxed_resources = glob("${prefix}.")
    File undemuxed_bam = "${prefix}.bam"
    File report_ccs2 = "ccs.report.json"
    Array[File?] report_ccs2_resources = glob("*.png")
    File? alarms = "alarms.json"
  }
}

task lima_guess {
  input {
    File undemuxed_bam
    File barcodes_fasta
    String prefix
    Boolean symmetric_barcodes = true
    Int add_memory_mb = 0

    Int nproc
    String log_level = "INFO"
    String docker_smrttools
  }
  Int BASE_MEM_MB = 4096
  Int TOTAL_MEM_MB = 4096 + add_memory_mb
  command {
    set -e 
    lima \
      -j ${nproc} \
      --peek-guess --guess-only \
      --hifi-preset ${true="SYMMETRIC-ADAPTERS" false="ASYMMETRIC" symmetric_barcodes} \
      --guess-file-json lima_guesses.report.json \
      --alarms alarms.json \
      ${undemuxed_bam} ${barcodes_fasta} \
      ${prefix}.consensusreadset.xml
  }
  runtime {
    cpu: nproc
    memory: "${TOTAL_MEM_MB}MB"
  }
  output {
    File infer_report = "lima_guesses.report.json"
  }
}

workflow pb_undo_demux_v2 {
  input {
    Array[File] hifi_reads
    Array[File] fail_reads
    Array[File] dataset_xmls
    Array[File] unbarcoded_reads
    File? barcodes_fasta
    String output_file_prefix = "all_samples_with_barcodes"
    Int add_memory_mb = 0

    String log_level = "INFO"
    Int nproc = 1
    # not used
    Int max_nchunks = 1
    String? tmp_dir
    String docker_smrttools = "642467479567.dkr.ecr.us-west-2.amazonaws.com/smrtlink-tropos-dev/smrttools:13.2.0.SNAPSHOT219443"
  }

  call lima_undo {
    input:
      hifi_reads = hifi_reads,
      fail_reads = fail_reads,
      dataset_xmls = dataset_xmls,
      unbarcoded_reads = unbarcoded_reads,
      prefix = output_file_prefix,
      log_level = log_level,
      nproc = nproc,
      add_memory_mb = add_memory_mb,
      docker_smrttools = docker_smrttools,
  }

  if (defined(barcodes_fasta)) {
    call lima_guess {
      input:
        undemuxed_bam = lima_undo.undemuxed_bam,
        barcodes_fasta = select_first([barcodes_fasta]),
        prefix = output_file_prefix + "-reanalyze",
        log_level = log_level,
        nproc = nproc,
        add_memory_mb = add_memory_mb,
        docker_smrttools = docker_smrttools,
    }
  }

  output {
    File dataset_undemuxed = lima_undo.dataset_undemuxed
    Array[File?] dataset_undemuxed_resources = lima_undo.dataset_undemuxed_resources
    File report_ccs2 = lima_undo.report_ccs2
    Array[File?] report_ccs2_resources = lima_undo.report_ccs2_resources
    File? report_inferred_barcodes = lima_guess.infer_report
  }

  meta {
    name: "Undo Demultiplexing (v2)"
    tags: "ccs barcoding internal"
    apiVersion: "2.0.0"
  }

  parameter_meta {
    eid_ccs: {
      fileTypeId: "PacBio.DataSet.ConsensusReadSet",
      name: "HiFi Reads",
      fieldNames: ["hifi_reads", "fail_reads", "dataset_xmls", "unbarcoded_reads"]
    }
    eid_barcode: {
      fileTypeId: "PacBio.DataSet.BarcodeSet",
      name: "Barcode Set for re-analysis (optional)",
      uuid: "43f950a9-8bde-3855-6b25-c13368069745",
      optional: true,
      fieldNames: ["barcodes_fasta"]
    }
    add_memory_mb: {
      name: "Add Task Memory (MB)",
      description: "Increasing this number allocates extra memory per task when submitting jobs to the compute backend."
    }
    output_file_prefix: {
      name: "Output File Prefix",
      description: "Base filename for dataset XML and BAM outputs."
    }
    report_ccs2: {
      fileTypeId: "PacBio.FileTypes.JsonReport",
      hidden: true
    }
    report_inferred_barcodes: {
      fileTypeId: "PacBio.FileTypes.JsonReport",
      hidden: true
    }
  }
}
