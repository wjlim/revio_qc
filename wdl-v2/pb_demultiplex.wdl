# AWS-compatible demultiplexing workflow for Revio/Vega HiFi datasets

version 1.0

task demultiplex {
  input {
    Array[File] hifi_reads
    Array[File] fail_reads
    Array[File] dataset_xmls
    File barcodes_fasta

    String prefix
    Boolean symmetric_barcodes = true
    Boolean peek_guess = true
    Boolean use_barcode_uuids = false
    Int? min_score
    Int? min_qv
    String? other_args
    String? new_dataset_name_arg
    File? biosamples_csv

    Int add_memory_mb = 0

    Int nproc
    String log_level = "INFO"
    String docker_smrttools
  }

  # Internal constants
  String INPUT_XML = "input.consensusreadset.xml"
  String HIFI_PREFIX = "${prefix}.hifi_reads"
  String DATASET_OUT_FN = "${HIFI_PREFIX}.consensusreadset.xml"
  String DATASTORE_OUT_FN = "${prefix}.barcodes.sample_reports.datastore.json"
  String LIMA_DEFAULT_ARGS = "--split-bam-named --dump-removed --output-missing-pairs"
  # local copy of barcodes FASTA, for convenient bundling with output
  String BARCODES_FN = "${prefix}.barcodes.fasta"
  Boolean IGNORE_BIOSAMPLES = (defined(biosamples_csv) && !use_barcode_uuids)
  # processing constraints
  Int MAX_NPROC_REPORT = 8
  Int NPROC_REPORT = if (nproc > MAX_NPROC_REPORT) then MAX_NPROC_REPORT else nproc
  # XXX this is excessive for most use cases, but will need to be increased
  # for large asymmetrically barcoded datasets.  it is not meant to be
  # user-overrideable, only
  Int LIMA_MEM_MB = 8192
  Int REPORT_MEM_MB = add_memory_mb + 4096 * (NPROC_REPORT + 1)
  Int ACTUAL_MEM_MB = if (REPORT_MEM_MB > LIMA_MEM_MB) then REPORT_MEM_MB else LIMA_MEM_MB

  command {
    set -o errexit;
    set -o pipefail;
    set -o errtrace;
    set -o nounset;
    set -o xtrace;

    cp "${barcodes_fasta}" ${BARCODES_FN}

    # Reconstruct something similar to the input dataset(s), with hifi and
    # fail reads BAMs in the appropriate places.  Because lima does not care
    # about the index file or need to know dataset size in advance, we can
    # skip dealing with .pbi files or computing dataset metadata attributes
    echo "INFO reconstructing input dataset XML"
    cat <<EOF > create_input_dataset.py
    import copy
    import uuid
    from pbcore.io import ConsensusReadSet
    from pbcore.io.dataset import ExternalResources, SupplementalResources
    from pbcommand.models.common import FileTypes
    hifi_bams = "${sep=";" hifi_reads}".split(";")
    fail_bams = "${sep=";" fail_reads}".split(";")
    xml_files = "${sep=";" dataset_xmls}".split(";")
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
      if bam_file:
        resource = copy.deepcopy(template_resource)
        resource.uniqueId = str(uuid.uuid4())
        resource.resourceId = bam_file
        ds_in.addExternalResources([resource], updateCount=False)
    for bam_file in fail_bams:
      if bam_file:
        resource = copy.deepcopy(template_resource)
        resource.uniqueId = str(uuid.uuid4())
        resource.metaType = FileTypes.BAM_CCS_FAILED.file_type_id
        resource.resourceId = bam_file
        ds_in.addSupplementalResources([resource])
    ds_in.write("${INPUT_XML}")
    EOF
    python3 create_input_dataset.py
    echo "Created XML dataset ${INPUT_XML}"
    if [ "${biosamples_csv}" != "" ]; then
      echo "Barcodes CSV from ${biosamples_csv}:"
      cat ${biosamples_csv}
    fi

    echo "INFO Demultiplexing hifi reads..."
    lima \
      -j ${nproc} \
      ${LIMA_DEFAULT_ARGS} \
      --log-level DEBUG \
      ${true="--peek-guess" false="" peek_guess} \
      --hifi-preset \
        ${true="SYMMETRIC-ADAPTERS" false="ASYMMETRIC" symmetric_barcodes} \
      ${"--min-score " + min_score} \
      ${"--min-qv " + min_qv} \
      ${true="--reuse-uuids" false="" use_barcode_uuids} \
      ${true="--output-missing-pairs" false="" use_barcode_uuids} \
      ${true="--ignore-xml-biosamples" false="" IGNORE_BIOSAMPLES} \
      ${new_dataset_name_arg} \
      ${"--biosample-csv " + biosamples_csv} \
      ${other_args} \
      --guess-file-json ${HIFI_PREFIX}.lima_guesses.report.json \
      --alarms alarms.json \
      ${INPUT_XML} ${BARCODES_FN} \
      ${DATASET_OUT_FN}

    # FIXME get these right the first time in lima
    if [ -f "${HIFI_PREFIX}.lima.summary" ]; then
      ln -s ${HIFI_PREFIX}.lima.summary ${HIFI_PREFIX}.lima.summary.txt
    fi
    if [ -f "${HIFI_PREFIX}.lima.guess" ]; then
      ln -s ${HIFI_PREFIX}.lima.guess ${HIFI_PREFIX}.lima.guess.txt
    fi

    echo "INFO Demultiplexing fail reads..."
    lima \
      -j ${nproc} \
      ${LIMA_DEFAULT_ARGS} \
      --log-level DEBUG \
      ${true="--peek-guess" false="" peek_guess} \
      --hifi-preset \
        ${true="SYMMETRIC-ADAPTERS" false="ASYMMETRIC" symmetric_barcodes} \
      ${"--min-score " + min_score} \
      ${"--min-qv " + min_qv} \
      ${true="--reuse-uuids" false="" use_barcode_uuids} \
      ${true="--ignore-xml-biosamples" false="" IGNORE_BIOSAMPLES} \
      ${new_dataset_name_arg} \
      ${"--biosample-csv " + biosamples_csv} \
      ${other_args} \
      --guess-file-json ${prefix}.fail_reads.lima_guesses.report.json \
      --alarms alarms.json \
      --fail-reads-only \
      ${INPUT_XML} ${BARCODES_FN} \
      ${prefix}.fail_reads.consensusreadset.xml

    # merge hifi and fail reads demux files
    finalize-dataset --log-level DEBUG ${DATASET_OUT_FN}

    # Barcodes report
    mkdir reports
    (cd reports && \
      python3 -m pbreports.report.barcode \
        --log-level ${log_level} \
        --nproc ${NPROC_REPORT} \
        --report-csv ${prefix}.barcodes.summary.csv \
        --per-barcode-reports ${DATASTORE_OUT_FN} \
        ../${DATASET_OUT_FN} ${prefix}.barcodes.report.json)
  }

  runtime {
    cpu: nproc
    memory: "${ACTUAL_MEM_MB}MB"
  }

  output {
    # lima output
    File dataset_xml = "${DATASET_OUT_FN}"
    Array[File] dataset_resources = glob("${prefix}.*")
    File? unbarcoded = "${HIFI_PREFIX}.unbarcoded.bam"
    File summary = "${HIFI_PREFIX}.lima.summary.txt"
    File? infer_log = "${HIFI_PREFIX}.lima.guess.txt"
    File? infer_report = "${HIFI_PREFIX}.lima_guesses.report.json"
#    File output_dir = "."
    File? alarms = "alarms.json"
    # barcode report output
    File report = "reports/${prefix}.barcodes.report.json"
    Array[File?] report_plot_pngs = glob("reports/*.png")
    Array[File?] report_plot_jsons = glob("reports/*.json.gz")
    File report_summary_csv = "reports/${prefix}.barcodes.summary.csv"
    File? reports_datastore = "reports/${DATASTORE_OUT_FN}"
  }
}

task get_dataset_info {
  input {
    Array[File] dataset_xmls
    Int add_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
  }
  command {
    set -o errexit;
    set -o pipefail;
    set -o errtrace;
    set -o nounset;
    echo "INFO extracting biosamples from input dataset"
    cat <<EOF > extract_biosamples.py
    from pbcore.io import ConsensusReadSet
    biosamples = []
    dataset_xmls = "${sep=";" dataset_xmls}".split(";")
    movie_names = set([])
    with ConsensusReadSet(*dataset_xmls,
                          strict=False,
                          skipCounts=True,
                          skipMissing=True) as ds_ccs:
      for collection in ds_ccs.metadata.collections:
        movie_names.add(collection.context)
        for biosample in collection.wellSample.bioSamples:
          for dna_bc in biosample.DNABarcodes:
            bc_uuid = dna_bc.uniqueId
            if not bc_uuid:
              bc_uuid = uuid.uuid4()
            biosamples.append((biosample.name, dna_bc.name, bc_uuid))
    # this will prefix all demux outputs
    prefix = "unnamed"
    if len(movie_names) == 1:
      prefix = list(movie_names)[0]
    elif len(movie_names) > 1:
      prefix = "multiple"
    with open("prefix.txt", "wt") as prefix_out:
      prefix_out.write(prefix)
    if len(biosamples) > 0:
      print("INFO Found %d barcodes in XML" % len(biosamples))
      with open("dataset_biosamples.csv", mode="wt") as csv:
          csv.write("BioSample,Barcode,UUID\n")
          csv.write("\n".join([",".join(row) for row in biosamples]))
    EOF
    python3 extract_biosamples.py
  }
  # this is probably excessive but we need to test with bloated dataset XMLs
  Int MIN_MEM_MB = 200
  Int TOTAL_MEM_MB = add_memory_mb + MIN_MEM_MB
  runtime {
    cpu: 1
    memory: "${TOTAL_MEM_MB}MB"
  }
  output {
    File? dataset_biosamples_csv = "dataset_biosamples.csv"
    String prefix = read_string("prefix.txt")
  }
}

task setup_demux {
  input {
    File barcodes
    Boolean symmetric_barcodes
    File? biosamples_csv
    String? biosamples_csv_str
    File? dataset_biosamples_csv
    Int add_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
  }
  String CSV_FINAL = "lima_biosamples.csv"
  command {
    set -o errexit;
    set -o pipefail;
    set -o errtrace;
    set -o nounset;

    # note that this will usually be a multi-line string, which confuses the
    # indentation and breaks inline code definitions in this task
    if [ ! -z "${biosamples_csv_str}" ]; then
      echo "INFO biosamples CSV string is defined"
      echo "${biosamples_csv_str}" > biosamples_in.csv
    elif [ ! -z "${biosamples_csv}" ] && [ -e "${biosamples_csv}" ]; then
      echo "INFO user biosamples CSV file is defined"
      cp "${biosamples_csv}" biosamples_in.csv
    fi
    # remove Windows line breaks if present
    if [ -f "biosamples_in.csv" ]; then
      tr -d '\r' < biosamples_in.csv > user_biosamples.csv
    fi

    if [ -f "user_biosamples.csv" ]; then
      echo "INFO using user-provided biosamples"
      cp user_biosamples.csv ${CSV_FINAL}
    elif [ ! -z "${dataset_biosamples_csv}" ] && [ -e "${dataset_biosamples_csv}" ]; then
      echo "INFO using biosamples from the dataset XML"
      cp "${dataset_biosamples_csv}" ${CSV_FINAL}
    else
      echo "WARNING No barcode pairs or biosample names defined"
    fi
  }
  # this is probably excessive but we need to test with bloated dataset XMLs
  Int MIN_MEM_MB = 200
  Int TOTAL_MEM_MB = add_memory_mb + MIN_MEM_MB
  runtime {
    cpu: 1
    memory: "${TOTAL_MEM_MB}MB"
  }
  output {
    File? lima_biosamples_csv = "${CSV_FINAL}"
  }
}

task auto_ccs_outputs_barcoded {
  input {
    File demultiplexed
    Int add_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
  }

  command {
    python3 \
      -m pbcoretools.tasks.auto_ccs_outputs_barcoded \
      --log-level ${log_level} \
      --nproc ${nproc} \
      `readlink -f ${demultiplexed}` \
      ccs_demultiplexed_outputs.datastore.json
  }
  # also probably an overestimate
  Int TOTAL_MEM_MB = add_memory_mb + 1024 * (nproc + 1)
  runtime {
    cpu: nproc
    memory: "${TOTAL_MEM_MB}MB"
  }
  output {
    File datastore = "ccs_demultiplexed_outputs.datastore.json"
#    File output_dir = "."
  }
}

workflow pb_demultiplex {
  input {
    Array[File] hifi_reads
    Array[File] fail_reads
    Array[File] dataset_xmls
    File barcodes_fasta
    File? biosamples_csv
    String? biosamples_csv_str
    String? new_dataset_name
    Int filter_min_qv = -1
    Boolean lima_symmetric_barcodes = true
    Boolean lima_peek_guess = true
    Int lima_min_score = -1
    Boolean use_barcode_uuids = false
    String? lima_overrides
    Int add_memory_mb = 0

    Int nproc = 8
    Int max_nchunks = 0
    String log_level = "INFO"
    String? tmp_dir
    String docker_smrttools = "642467479567.dkr.ecr.us-west-2.amazonaws.com/smrtlink-tropos-dev/smrttools:13.2.0.SNAPSHOT219443"
  }

  if (defined(filter_min_qv) && (filter_min_qv > -1)) {
    Int actual_min_qv = select_first([filter_min_qv])
  }
  if (lima_min_score > -1) {
    Int actual_min_score = lima_min_score
  }

  call get_dataset_info {
    input:
      dataset_xmls = dataset_xmls,
      add_memory_mb = add_memory_mb,
      log_level = log_level,
      docker_smrttools = docker_smrttools
  }

  call setup_demux {
    input:
      dataset_biosamples_csv = get_dataset_info.dataset_biosamples_csv,
      barcodes = barcodes_fasta,
      biosamples_csv = biosamples_csv,
      biosamples_csv_str = biosamples_csv_str,
      symmetric_barcodes = lima_symmetric_barcodes,
      add_memory_mb = add_memory_mb,
      log_level = log_level,
      docker_smrttools = docker_smrttools,
  }

  # workaround for services behavior (null string becomes empty string)
  String new_dataset_name_ = select_first([new_dataset_name, ""])
  if (defined(new_dataset_name) && new_dataset_name_ != "") {
    String? new_dataset_name_arg = "--dataset-name '${new_dataset_name}'"
  }

  call demultiplex {
    input:
      hifi_reads = hifi_reads,
      fail_reads = fail_reads,
      dataset_xmls = dataset_xmls,
      barcodes_fasta = barcodes_fasta,
      prefix = get_dataset_info.prefix,
      symmetric_barcodes = lima_symmetric_barcodes,
      peek_guess = lima_peek_guess,
      min_score = actual_min_score,
      min_qv = actual_min_qv,
      new_dataset_name_arg = new_dataset_name_arg,
      biosamples_csv = setup_demux.lima_biosamples_csv,
      use_barcode_uuids = use_barcode_uuids,
      other_args = lima_overrides,
      add_memory_mb = add_memory_mb,
      nproc = nproc,
      log_level = log_level,
      docker_smrttools = docker_smrttools,
  }

 #call auto_ccs_outputs_barcoded {
 #  input:
 #    demultiplexed = lima.dataset_xml,
 #    add_memory_mb = add_memory_mb,
 #    nproc = nproc,
 #    log_level = log_level
 #    docker_smrttools = docker_smrttools,
 #}

  Array[File?] report_plots = flatten([demultiplex.report_plot_pngs,
                                       demultiplex.report_plot_jsons])
  output {
    File dataset_demultiplexed = demultiplex.dataset_xml
    Array[File] dataset_demultiplexed_resources = demultiplex.dataset_resources
    File report_barcodes = demultiplex.report
    Array[File?] report_barcodes_resources = report_plots
    File summary_csv = demultiplex.report_summary_csv
    File lima_summary = demultiplex.summary
    File? lima_infer_log = demultiplex.infer_log
    File? barcoded_reports_datastore = demultiplex.reports_datastore
    #File demuxed_files_datastore = auto_ccs_outputs_barcoded.datastore
    File? unbarcoded = demultiplex.unbarcoded
    #File demultiplexing_files = demultiplex.output_dir
    #File fastx_files = auto_ccs_outputs_barcoded.output_dir
    File? user_barcodes_csv = setup_demux.lima_biosamples_csv
  }

  meta {
    name: "Demultiplex Barcodes (v2)"
    description: "Demultiplex barcoded data, using HiFi reads"
    tags: "ccs barcode internal"
    apiVersion: "2.0.0"
  }

  parameter_meta {
    eid_ccs: {
      fileTypeId: "PacBio.DataSet.ConsensusReadSet",
      name: "HiFi Reads",
      fieldNames: ["hifi_reads", "fail_reads", "dataset_xmls"]
    }
    eid_barcode: {
      fileTypeId: "PacBio.DataSet.BarcodeSet",
      name: "Barcode Set",
      fieldNames: ["barcodes_fasta"]
    }
    lima_symmetric_barcodes: {
      hidden: false,
      advanced: false,
      choiceLabels: ["Yes", "No"],
      name: "Same Barcodes on Both Ends of Sequence",
      description: "\"Yes\" expects the same barcode on both ends of the insert sequence (SYMMETRIC-ADAPTERS preset to lima demultiplexing tool).  \"No\" expects different barcodes on each end of the insert (ASYMMETRIC preset)."
    }
    filter_min_qv: {
      hidden: false,
      advanced: true,
      name: "Min. CCS Predicted Accuracy (Phred scale)",
      description: "Phred-scale (integer) cutoff to filter HiFi reads.  The default CCS output is already filtered at Q20 or 99% predicted accuracy.  A value of -1 means do no filtering on read quality."
    }
    biosamples_csv: {
      hidden: false,
      advanced: false,
      required: true,
      name: "Barcoded Sample File Name",
      description: "After downloading the Autofilled Barcode Name File, fill out the biological sample names for each used barcode in the column Bio Sample Name and delete rows of unused barcodes. Upload the file here."
    }
    biosamples_csv_str: {
      hidden: false,
      advanced: true,
      name: "Barcoded Sample CSV",
      description: "CSV string defining barcoded samples"
    }
    new_dataset_name: {
      hidden: false,
      advanced: false,
      required: true,
      name: "Demultiplexed Output Data Set Name",
      description: "This analysis creates a copy of the input data set, renames it to the name provided here, and creates demultiplexed child data sets linked to it. The input data set remains separate and unmodified."
    }
    lima_peek_guess: {
      hidden: true,
      name: "Infer Barcodes Used",
      description: "Try to infer the used barcodes subset, by peeking at the first 50,000 ZMWs, whitelisting barcode pairs with more than 10 counts and mean score \u2265 45."
    }
    use_barcode_uuids: {
      hidden: true
    }
    lima_min_score: {
      name: "Minimum Barcode Score",
      description: "Reads below this score are removed from the demultiplexed BAM files and corresponding datasets.  The default of -1 means to rely on the lima presets to determine score cutoff"
    }
    add_memory_mb: {
      name: "Add Task Memory (MB)",
      description: "Increasing this number allocates extra memory per task when submitting jobs to the compute backend."
    }
    lima_overrides: {
      name: "Advanced lima Options",
      description: "A space-separated list of arguments to lima. Not all arguments supported on the command line may be used here, and HPC settings cannot be modified."
    }
    report_barcodes: {
      fileTypeId: "PacBio.FileTypes.JsonReport",
      hidden: true
    }
    report_barcodes_plots: {
      fileTypeId: "PacBio.FileTypes.png",
      hidden: true
    }
    lima_summary: {
      fileTypeId: "PacBio.FileTypes.txt",
      name: "Barcode Summary"
    }
    summary_csv: {
      fileTypeId: "PacBio.FileTypes.csv",
      name: "Barcoding Summary CSV"
    }
    lima_infer_log: {
      fileTypeId: "PacBio.FileTypes.txt",
      name: "Inferred Barcodes"
    }
    user_barcodes_csv: {
      fileTypeId: "PacBio.FileTypes.csv",
      name: "User-Input Barcoded Samples"
    }
  }
}
