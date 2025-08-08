# Mock analysis workflow for testing containerization

version 1.0

task mock_analysis {
  input {
    File dataset
    File eid_ref_dataset
    Boolean param_a = false
    String param_b = ""
    Int param_c = 0
    Float param_d = 0.99
    String python_docker = "quay.io/biocontainers/python:3.10.2"

    String log_level = "INFO"
    Int nproc = 1
    Int ngpu = 0
  }
  command {
    python3 <<EOF
    import json
    import os.path as op
    report_d = dict(
      id="mock_analysis",
      title="Mock Analysis Report",
      attributes=[
        dict(id="metric_a", value="${param_a}" == "true", name="Metric A"),
        dict(id="metric_b", value="${param_b}", name="Metric B"),
        dict(id="metric_c", value=${param_c}, name="Metric C"),
        dict(id="metric_d", value=${param_d}, name="Metric D"),
      ],
      tables=[],
      plotGroups=[],
      dataset_uuids=[])
    with open("mock_analysis.report.json", "wt") as json_out:
      json_out.write(json.dumps(report_d))
    EOF
  }
  runtime {
    docker: python_docker
    cpu: 1
    gpu: ngpu
    memory: "128MB"
  }
  output {
    File report = "mock_analysis.report.json"
  }
}

workflow dev_diagnostic_container {
  input {
    File? eid_ccs
    File? eid_subread
    File eid_ref_dataset
    Boolean param_a = false
    String param_b = ""
    Int param_c = 0
    Float param_d = 0.99
    String param_e = "asdf"
    Boolean param_f = false
    Boolean enable_gpu = false
    String python_docker = "quay.io/biocontainers/python:3.10.2"

    Int nproc = 1
    Int max_nchunks = 100
    String log_level = "INFO"
    String? tmp_dir
  }

  call mock_analysis {
    input:
      dataset = select_first([eid_ccs, eid_subread]),
      eid_ref_dataset = eid_ref_dataset,
      param_a = param_a,
      param_b = param_b,
      param_c = param_c,
      param_d = param_d,
      python_docker = python_docker,
      nproc = nproc,
      ngpu = if (enable_gpu) then 1 else 0,
      log_level = log_level,
  }

  output {
    File report_mock_analysis = mock_analysis.report
  }

  meta {
    name: "Mock Containerized Application"
    tags: "ccs analysis dev"
  }

  parameter_meta {
    eid_ccs: {
      name: "HiFi Reads"
    }
    eid_subread: {
      name: "Subreads"
    }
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
    python_docker: {
      name: "Docker image for SMRT Tools",
      description: "Docker image for SMRT Tools"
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
