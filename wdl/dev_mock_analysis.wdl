# Mock analysis workflow for testing auto-analysis behavior

version 1.0

task mock_analysis {
  input {
    File eid_ccs
    File eid_ref_dataset
    Boolean param_a = false
    String param_b = ""
    Int param_c = 0
    Float param_d = 0.99

    String log_level = "INFO"
    Int nproc = 1
  }
  command <<<
    python3 <<EOF
    import os.path
    from pbcommand.models.report import Report, Attribute
    from pbcore.io import ConsensusReadSet, ReferenceSet
    ds = ConsensusReadSet(os.path.realpath("~{eid_ccs}"), skipCounts=True)
    ref = ReferenceSet(os.path.realpath("~{eid_ref_dataset}"), skipCounts=True)
    Report(
      "mock_analysis",
      attributes=[
        Attribute("metric_a", value="~{param_a}" == "true"),
        Attribute("metric_b", value="~{param_b}"),
        Attribute("metric_c", value=~{param_c}),
        Attribute("metric_d", value=~{param_d}),
      ],
      title="Mock Analysis Report",
      dataset_uuids=(ds.uuid,ref.uuid)).write_json("mock_analysis.report.json")
    EOF
  >>>
  runtime {
    cpu: 1
    memory: "500MB"
    backend: "Local"
  }
  output {
    File report = "mock_analysis.report.json"
  }
}

workflow dev_mock_analysis {
  input {
    File eid_ccs
    File eid_ref_dataset
    Boolean param_a = false
    String param_b = ""
    Int param_c = 0
    Float param_d = 0.99
    String param_e = "asdf"
    Boolean param_f = false

    Int nproc = 1
    Int max_nchunks = 100
    String log_level = "INFO"
    String? tmp_dir
  }

  call mock_analysis {
    input:
      eid_ccs = eid_ccs,
      eid_ref_dataset = eid_ref_dataset,
      param_a = param_a,
      param_b = param_b,
      param_c = param_c,
      param_d = param_d,
      log_level = log_level
  }

  output {
    File report_mock_analysis = mock_analysis.report
  }

  meta {
    name: "Mock Analysis Application"
    tags: "ccs analysis dev"
  }

  parameter_meta {
    eid_ref_dataset: {
      name: "Reference Genome",
      uuid: "160bddb5-ee8d-0e29-28b3-f407258e2f3e"
    }
    param_a: {
      name: "Param A",
      description: "Parameter A boolean",
      advanced: false
    }
    param_b: {
      name: "Param B",
      description: "Parameter B string"
    }
    param_c: {
      name: "Param C",
      description: "Parameter C integer"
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
      style: "radio"
    }
    param_f: {
      name: "Param F",
      description: "Parameter F boolean, menu style",
      style: "menu",
      choiceLabels: ["Yes", "No"]
    }
    report_mock_analysis: {
      fileTypeId: "PacBio.FileTypes.JsonReport",
      name: "Mock Analysis Report",
      hidden: true
    }
  }
}
