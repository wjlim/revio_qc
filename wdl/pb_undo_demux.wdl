# Undo Demultiplexing

version 1.0

import "pb_ccs.wdl"

task lima_undo {
  input {
    File ccsxml
    String prefix

    String log_level = "INFO"
    Int nproc = 1
  }
  String ofn = "${prefix}.consensusreadset.xml"
  command {
    set -e

    dataset \
      --log-level ${log_level} \
      --log-file dataset-absolutize.log \
      absolutize \
      --output-xml absolutized.consensusreadset.xml \
      `readlink -f ${ccsxml}`

    lima-undo \
      --log-level ${log_level} \
      --log-file lima-undo.log \
      --num-threads ${nproc} \
      --alarms alarms.json \
      absolutized.consensusreadset.xml \
      ${ofn}

    # remove reference to the unassigned reads BAM
    python3 <<EOF
    from pbcore.io.dataset.DataSetMembers import SupplementalResources
    from pbcore.io import ConsensusReadSet
    ds = ConsensusReadSet("${ofn}", trustCounts=True)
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
    ds.write("${ofn}")
    EOF
  }
  runtime {
    cpu: nproc
    memory: "4GB"
  }
  output {
    File undemuxed = "${ofn}"
    File? alarms = "alarms.json"
  }
}

task lima_guess {
  input {
    File reads
    File barcodes
    String prefix
    Boolean symmetric_barcodes = true

    Int mem_gb = 2
    Int base_memory_mb = 0
    Int nproc
    String log_level = "INFO"
  }
  command {
    set -e 
    lima \
      -j ${nproc} \
      --peek-guess \
      --guess-only \
      --ignore-xml-biosamples \
      --hifi-preset ${true="SYMMETRIC-ADAPTERS" false="ASYMMETRIC" symmetric_barcodes} \
      --guess-file-json lima_guesses.report.json \
      --alarms alarms.json \
      `readlink -f ${reads}` \
      `readlink -f ${barcodes}` \
      ${prefix}.consensusreadset.xml
  }
  Int total_mem_mb = mem_gb * 1024 + base_memory_mb
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File infer_report = "lima_guesses.report.json"
  }
}

workflow pb_undo_demux {
  input {
    File eid_ccs
    File? eid_barcode
    String output_file_prefix = "all_samples_with_barcodes"

    String log_level = "INFO"
    Int nproc = 1
    # not used
    Int max_nchunks = 1
    String? tmp_dir
  }

  call lima_undo {
    input:
      ccsxml = eid_ccs,
      prefix = output_file_prefix,
      log_level = log_level,
      nproc = nproc
  }

  call pb_ccs.pbreports_ccs2 {
    input:
      ccsxml = lima_undo.undemuxed,
      log_level = log_level
  }

  if (defined(eid_barcode)) {
    call lima_guess {
      input:
        reads = lima_undo.undemuxed,
        barcodes = select_first([eid_barcode]),
        prefix = output_file_prefix + "-reanalyze",
        log_level = log_level,
        nproc = nproc
    }
  }

  output {
    File undemuxed = lima_undo.undemuxed
    File report_ccs2 = pbreports_ccs2.report
    File? report_inferred_barcodes = lima_guess.infer_report
  }

  meta {
    name: "Undo Demultiplexing"
    tags: "ccs barcoding"
  }

  parameter_meta {
    eid_barcode: {
      name: "Barcode Set for re-analysis (optional)",
      uuid: "43f950a9-8bde-3855-6b25-c13368069745"
    }
  }
}
