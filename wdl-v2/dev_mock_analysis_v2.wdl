# Mock analysis workflow for integration testing

version 1.0

task mock_analysis {
  input {
    Array[File] hifi_reads
    Array[File]? fail_reads
    File? reference_fasta
    File? reference_fasta_fai
    Boolean param_a = false
    String param_b = ""
    Int param_c = 0
    Float param_d = 0.99
    String param_e = "asdf"
    Boolean param_f = false
    Int exit_code = 0

    String docker_smrttools
    String log_level = "INFO"
    Int nproc = 1
  }

  # https://commons.wikimedia.org/wiki/File:Empty.png
  String EMPTY_PNG = "iVBORw0KGgoAAAANSUhEUgAAAsAAAAGMAQMAAADuk4YmAAAAA1BMVEX///+nxBvIAAAAAXRSTlMAQObYZgAAADlJREFUeF7twDEBAAAAwiD7p7bGDlgYAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAwAGJrAABgPqdWQAAAABJRU5ErkJggg=="

  command {
    set -e

    python3 <<EOF
    import base64
    import json
    import os.path as op
    hifi_bams = "${sep=";" hifi_reads}".split(";")
    fail_bams = "${sep=";" fail_reads}".split(";")
    with open("empty_plot.png", "wb") as plot_out:
      plot_out.write(base64.b64decode(b"${EMPTY_PNG}"))
    report_d = dict(
      id="mock_analysis",
      title="Mock Analysis Report",
      attributes=[
        dict(id="metric_a", value="${param_a}" == "true", name="Metric A"),
        dict(id="metric_b", value="${param_b}", name="Metric B"),
        dict(id="metric_c", value=${param_c}, name="Metric C"),
        dict(id="metric_d", value=${param_d}, name="Metric D"),
        dict(id="metric_e", value="${param_e}", name="Metric E"),
        dict(id="metric_f", value="${param_f}" == "true", name="Metric F"),
        dict(id="n_hifi_bams", value=len(hifi_bams), name="HiFi reads files"),
        dict(id="n_fail_bams", value=len(fail_bams), name="Fail reads files"),
      ],
      tables=[
        dict(id="mock_table",
             title="Mock table",
             columns=[
               dict(id="sample",
                    header="Mock sample name",
                    values=["Sample_A", "Sample_B", "Sample_C"]),
               dict(id="mock_column_1",
                    header="Mock metric 1",
                    values=[1,2000,987654321]),
               dict(id="mock_column_2",
                    header="Mock metric 2 (%)",
                    values=[0.01,0.5,0.9999999])])
      ],
      # FIXME consolidate the redundant plot model attributes
      plotGroups=[
        dict(id="mock_plots",
             title="Mock plot group",
             legend="Mock plot group",
             plots=[dict(id="mock_plot",
                         caption="Empty plot",
                         title="Empty plot",
                         image="empty_plot.png")])],
      dataset_uuids=[])
    with open("mock_analysis.report.json", "wt") as json_out:
      json_out.write(json.dumps(report_d, indent=2))
    EOF

    echo "Metric A: ${param_a}" > mock_analysis.summary.txt
    echo "Metric B: ${param_b}" >> mock_analysis.summary.txt
    echo "Metric C: ${param_c}" >> mock_analysis.summary.txt
    echo "Metric D: ${param_d}" >> mock_analysis.summary.txt
    echo "Metric E: ${param_e}" >> mock_analysis.summary.txt
    echo "Metric F: ${param_f}" >> mock_analysis.summary.txt

    exit ${exit_code}
  }
  runtime {
    cpu: 1
    memory: "128MB"
  }
  output {
    File report = "mock_analysis.report.json"
    Array[File?] plot_pngs = glob("*.png")
    File summary = "mock_analysis.summary.txt"
  }
}

workflow dev_mock_analysis_v2 {
  input {
    Array[File] hifi_reads
    Array[File]? fail_reads
    File? reference_fasta
    File? reference_fasta_fai
    File? barcodes
    File? targets_bed
    Boolean param_a = false
    String param_b = ""
    Int param_c = 0
    Float param_d = 0.99
    String param_e = "asdf"
    Boolean param_f = false
    Int exit_code = 0
    String docker_smrttools = "642467479567.dkr.ecr.us-west-2.amazonaws.com/smrtlink-tropos-dev/smrttools:13.2.0.SNAPSHOT219443"

    Int nproc = 1
    Int max_nchunks = 100
    String log_level = "INFO"
    String? tmp_dir
  }

  call mock_analysis {
    input:
      hifi_reads = hifi_reads,
      fail_reads = fail_reads,
      reference_fasta = reference_fasta,
      reference_fasta_fai = reference_fasta_fai,
      param_a = param_a,
      param_b = param_b,
      param_c = param_c,
      param_d = param_d,
      param_e = param_e,
      param_f = param_f,
      docker_smrttools = docker_smrttools,
      log_level = log_level,
      exit_code = exit_code
  }

  output {
    File report_mock_analysis = mock_analysis.report
    Array[File?] report_mock_analysis_resources = mock_analysis.plot_pngs
    File summary_txt = mock_analysis.summary
  }

  meta {
    name: "Mock Analysis Application (v2)"
    tags: "ccs analysis auto-analysis dev"
    apiVersion: "2.0.0"
  }

  parameter_meta {
    # Implicit entry point datasets.  Unlike in earlier workflows, these are
    # not WDL inputs, but instead define mappings from the SMRT Link analysis
    # jobs API to the actual WDL inputs
    eid_ccs: {
      fileTypeId: "PacBio.DataSet.ConsensusReadSet",
      name: "HiFi Reads",
      fieldNames: ["hifi_reads", "fail_reads"]
    }
    eid_ref_dataset: {
      fileTypeId: "PacBio.DataSet.ReferenceSet",
      name: "Reference Genome",
      uuid: "160bddb5-ee8d-0e29-28b3-f407258e2f3e",
      fieldNames: ["reference_fasta", "reference_fasta_fai"],
      optional: true
    }
    eid_barcode: {
      fileTypeId: "PacBio.DataSet.BarcodeSet",
      name: "Barcodes",
      fieldNames: ["barcodes"],
      optional: true
    }
    eid_bedfile: {
      fileTypeId: "PacBio.DataSet.BedSet",
      name: "Targets BED",
      fieldNames: ["targets_bed"],
      optional: true
    }
    # Task options
    param_a: {
      name: "Param A",
      description: "Parameter A boolean",
      advanced: false
    }
    param_b: {
      name: "Param B",
      description: "Parameter B string",
      advanced: true
    }
    param_c: {
      name: "Param C",
      description: "Parameter C integer",
      advanced: true
    }
    param_d: {
      name: "Param D",
      description: "Parameter D float, hidden",
      hidden: true
    }
    param_e: {
      name: "Param E",
      description: "Parameter E string, multiple choice",
      choices: ["asdf", "qwerty"],
      style: "radio",
      advanced: true
    }
    param_f: {
      name: "Param F",
      description: "Parameter F boolean, menu style",
      style: "menu",
      choiceLabels: ["Yes", "No"],
      advanced: true
    }
    exit_code: {
      name: "Exit code",
      description: "Optional override for task exit code, for testing failure modes.  Change to a value between 1 and 255 to fail the workflow.",
      advanced: true
    }
    # Output files
    report_mock_analysis: {
      fileTypeId: "PacBio.FileTypes.JsonReport",
      name: "Mock Analysis Report",
      hidden: true
    }
    report_mock_analysis_resources: {
      fileTypeId: "PacBio.FileTypes.png",
      hidden: true
    }
    summary_txt: {
      fileTypeId: "PacBio.FileTypes.txt",
      name: "Mock Analysis Summary"
    }
  }
}
