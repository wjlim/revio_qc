# AWS-compatible PureTarget repeat expansion workflow to genotype and
# characterize tandem repeat expansions.
# This workflow assumes a demultiplexed input with 5mC called
# required binaries: pbmm2, trgt, puretarget-qc
# + target enrichment dependencies.

version 1.0

task collect_inputs {
  input {
    Array[File] hifi_reads
    Array[File]? fail_reads
    File? karyotypes_csv
    Int add_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
    String docker_smrttools
  }
  Int MAX_NPROC = 16
  Int nproc_actual = if (nproc > MAX_NPROC) then MAX_NPROC else nproc
  command {
    set -e
    python3 <<EOF
    from pbcoretools.tasks.collect_puretarget_inputs import collect_bam_files
    hifi_bams = "${sep=";" hifi_reads}".split(";")
    fail_bams = "${sep=";" select_first([fail_reads,[]])}".split(";") if "${sep=";" select_first([fail_reads,[]])}" else []
    karyotypes_csv = "${karyotypes_csv}"
    if karyotypes_csv == "":
        karyotypes_csv = None
    collect_bam_files(hifi_bams=hifi_bams,
                      fail_bams=fail_bams,
                      karyotypes_csv=karyotypes_csv,
                      nproc=${nproc},
                      biosamples_out="biosamples.txt",
                      trgt_karyotypes_out="sample_karyotypes.txt")
    EOF
  }
  Int total_memory_mb = 4096 + add_memory_mb
  runtime {
    cpu: nproc_actual
    memory: "${total_memory_mb}MB"
  }
  output {
    Array[File] chunks = glob("*.unmapped.bam")
    Array[String] sample_names = read_lines("biosamples.txt")
    Array[String] sample_karyotypes = read_lines("sample_karyotypes.txt")
  }
}

task pbmm2_align_hifi {
  input {
    File unmapped
    File reference
    String biosample_name
    Float min_concordance = 70
    Int min_length = 50
    String? pbmm2_overrides
    Int base_memory_mb

    Int nproc = 1
    String log_level = "DEBUG"
    String? tmp_dir
    String docker_smrttools

    Int genome_length_mb = 3300
  }
  Int nproc_pbindex = if (nproc > 16) then 16 else nproc
  String output_bam = "${biosample_name}.mapped.bam"
  command {
    set -vex

    pbmm2 \
      align \
      --log-level ${log_level} \
      --log-file pbmm2.log \
      --alarms alarms.json \
      -j ${nproc} \
      --sort \
      --preset HiFi \
      --report-json mapping_stats.report.json \
      --min-gap-comp-id-perc ${min_concordance} \
      --min-length ${min_length} \
      --sample "${biosample_name}" \
      ${pbmm2_overrides} \
      ${reference} \
      ${unmapped} \
      ${output_bam}

    pbindex --num-threads ${nproc_pbindex} ${output_bam}
  }
  # we do not use precalculated indices in our references, so we need to index
  # on the fly which consumes more memory
  Int mem_scale_factor = 6
  Int total_mem_mb = base_memory_mb + 4096 + (genome_length_mb * mem_scale_factor) + (nproc * 256)
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File mapped_bam = "${output_bam}"
    File mapped_bam_bai = "${output_bam}.bai"
    File mapped_bam_pbi = "${output_bam}.pbi"
    File report = "mapping_stats.report.json"
  }
}

task get_reads_overlapping_repeats {
  input {
    File mapped_bam
    File mapped_bam_bai
    File target_bed
    Int expand_size = 3000
    String sample_name

    Int nproc = 1
    Int add_memory_mb = 0
    String docker_smrttools
  }

  Int total_mem_mb = 4096 + add_memory_mb
  String output_name = "${sample_name}.pbmm2.repeats.bam"
  String index_name = "${output_name}.bai"
  String output_name_with_index = "${output_name}##idx##${index_name}"
  String expanded_bed_name = "${sample_name}.expanded.bed"
  command <<<
    set -e
    awk -v sz=~{expand_size} '{if ($2 < sz) { print $1"\t0\t"$3 + sz} else {print $1"\t"$2 - sz"\t"$3 + sz} }' `readlink -f ~{target_bed}` >~{expanded_bed_name}
    samtools view --write-index -M -L ~{expanded_bed_name} -o ~{output_name_with_index} ~{mapped_bam}
  >>>

  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File repeats_reads = "${output_name}"
    File repeats_index = "${index_name}"
  }
}

task trgt_genotype {
  input {
    File mapped_bam
    File mapped_bam_bai
    File reference
    File reference_index
    File target_bed
    String sample_name
    String sample_karyotype
    String tmp_dir

    Int nproc = 8
    String docker_smrttools
  }
  String prefix = "${sample_name}.trgt"
  String ref_name = "reference.fasta"
  command {
    set -e

    ln -s ${reference}  ${ref_name}
    ln -s ${reference_index}  ${ref_name}.fai
    options=""
    if [[ ! -z ${sample_karyotype} && ${sample_karyotype} != "null" ]]; then
      options="--karyotype ${sample_karyotype}"
    fi
    trgt \
      --verbose \
      genotype \
      --threads ${nproc} \
      --flank-len=300 \
      --genotyper=cluster \
      --aln-scoring=1,1,0,1,1,200 \
      --min-read-quality=-1.0 \
      --max-depth=10000 \
      --reads ${mapped_bam} \
      --repeats ${target_bed} \
      --genome ${ref_name} \
      --output-prefix ${prefix} \
      $options

    gunzip -c "${prefix}.vcf.gz" > ${prefix}.vcf
    samtools sort -o ${prefix}.sorted.spanning.bam ${prefix}.spanning.bam
    samtools index ${prefix}.sorted.spanning.bam
  }
  runtime {
    cpu: nproc
    memory: "16GB"
  }
  output {
    File vcf = "${prefix}.vcf"
    File spanning_bam = "${prefix}.sorted.spanning.bam"
    File spanning_index = "${prefix}.sorted.spanning.bam.bai"
  }
}

task trgt_plot {
  input {
    File target_bed
    File vcf
    File spanning
    File spanning_index
    File reference
    File reference_index
    String sample_name
    Boolean methylation = false
    Boolean waterfall = false
    String docker_smrttools
  }
  String show = if (methylation) then "meth" else "motifs"
  String plot_type = if (waterfall) then "waterfall" else "allele"
  String output_prefix = "${sample_name}_${show}_${plot_type}"
  command <<<
    for i in $(grep -v "^#" ~{vcf}  | awk -F"[=:\t;]" '{print $9}'); do
      trgt plot \
           --repeat-id $i \
           --genome ~{reference} \
           --repeats ~{target_bed} \
           --spanning-reads ~{spanning} \
           --vcf ~{vcf} \
           --show ~{show} \
           --plot-type ~{plot_type} \
           --image $(printf $i).trvz.svg
    done;
    python3 -m zipfile -c ~{output_prefix}.trvz_alleles.zip *.trvz.svg
  >>>
  runtime {
    cpu: 1
    memory: "4GB"
  }
  output {
    File images = "${output_prefix}.trvz_alleles.zip"
  }
}

task pbreports_target_enrichment_puretarget {
  input {
    Array[File] demuxed_ccs
    File target_bed
    File puretarget_qc_report
    Array[File] mapped_bams
    Array[File] mapped_bam_pbis
    String boxplots_target_order = "bedfile"
    Int pad_bed_regions_bp = 0
    Int add_memory_mb = 0
    String log_level = "INFO"
    String docker_smrttools
  }
  command <<<
    set -e

    # workaround to provide indexes for input BAMs on the cloud
    mkdir input_reads
    for BAM in ~{sep=" " demuxed_ccs}; do
      FTMP=$(python3 -c "import uuid; print(str(uuid.uuid4()).split('-')[0])")
      ln -s $BAM input_reads/${FTMP}.bam
      if [ -f "${BAM}.pbi" ]; then
        ln -s ${BAM}.pbi input_reads/${FTMP}.bam.pbi
      else
        pbindex input_reads/${FTMP}.bam
      fi
    done
    # end of workaround

    mkdir mapped_reads
    for BAM in ~{sep=" " mapped_bams}; do
      ln -s $BAM mapped_reads/
    done
    for PBI in ~{sep=" " mapped_bam_pbis}; do
      ln -s $PBI mapped_reads/
    done

    python3 -m pbreports.report.target_enrichment_puretarget \
      --log-level ~{log_level} \
      --log-file pbreports.log \
      -o target_enrichment_puretarget.report.json \
      --samples-csv sample_summary.csv \
      --puretarget-qc-report ~{puretarget_qc_report} \
      --boxplots-target-order ~{boxplots_target_order} \
      --target-buffer ~{pad_bed_regions_bp} \
      --boxplots-boxes-per-panel 25 \
      --ignore-duplicates \
      --plot-read-coverage \
      --demuxed-ccs input_reads/*.bam \
      --target-bed ~{target_bed} \
      --mapped-bams mapped_reads/*.bam
  >>>
  Int total_mem_mb = 8192 + add_memory_mb
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "target_enrichment_puretarget.report.json"
    Array[File?] plot_pngs = glob("*.png")
    File summary_csv = "sample_summary.csv"
  }
}

task puretarget_qc {
  input {
    File ref_fasta
    File target_bed 
    Array[String] sample_names
    Array[File] vcfs
    Array[File] mapped_bams
    Array[File] spanning_bams
    Int add_memory_mb = 0
    String docker_smrttools
  }

  String out_prefix = "puretarget"
  command <<<
    set -e
    mapped_bams=$(for i in ~{sep=" " mapped_bams}; do echo $(readlink -f ${i}); done | tr '\n' ',' | sed 's/,$//');
    spanning_bams=$(for i in ~{sep=" " spanning_bams}; do echo $(readlink -f ${i}); done | tr '\n' ',' | sed 's/,$//');
    vcfs=$(for i in ~{sep=" " vcfs}; do echo $(readlink -f ${i}); done | tr '\n' ',' | sed 's/,$//');
    puretarget-qc \
             --catalog ~{target_bed} \
             --sample-names ~{sep="," sample_names} \
             --bams ${mapped_bams} \
             --spanning ${spanning_bams} \
             --vcf ${vcfs} \
             --output-prefix ~{out_prefix}
    ln -s ~{out_prefix}.genotype.csv \
      ~{out_prefix}.repeat_expansion_genotypes.csv
  >>>
  Int total_mem_mb = 8192 + add_memory_mb
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
 
  output {
    File report = "${out_prefix}.report.json"
    File genotype = "${out_prefix}.repeat_expansion_genotypes.csv"
  }
}

task collect_outputs {
  input {
    Array[File] trvz_motifs_allele_files
    Array[File] trvz_meth_allele_files
    Array[File] trvz_motifs_waterfall_files
    Array[File] trvz_meth_waterfall_files
    Array[File] reads_overlapping_repeats
    Array[File] indices_overlapping_repeats
    Array[File] vcfs
    Array[File] spanning_bams
    Array[File] spanning_indices
    Int add_memory_mb = 0
    String docker_smrttools
  }

  String motifs_allele_trvz_out = "trgt_motifs_allele.zip"
  String meth_allele_trvz_out = "trgt_meth_allele.zip"
  String motifs_waterfall_trvz_out = "trgt_motifs_waterfall.zip"
  String meth_waterfall_trvz_out = "trgt_meth_waterfall.zip"
  String repeat_reads_out = "repeat_reads.zip"
  String vcfs_out = "trgt_vcfs.zip"
  String spanning_bams_out = "spanning_BAM.zip"
  command <<<
    set -e
    cat <<EOF >zip_results.py
    import zipfile
    import os.path
    import sys
    zip_file_name = sys.argv[1]
    inputs = sys.argv[2:]
    with zipfile.ZipFile(zip_file_name,
                         mode="w",
                         compression=zipfile.ZIP_DEFLATED) as zip_out:
      for input_file in inputs:
        zip_out.write(input_file, os.path.basename(input_file))
    EOF

    python3 zip_results.py ~{motifs_allele_trvz_out} ~{sep=" " trvz_motifs_allele_files}
    python3 zip_results.py ~{meth_allele_trvz_out} ~{sep=" " trvz_meth_allele_files}
    python3 zip_results.py ~{motifs_waterfall_trvz_out} ~{sep=" " trvz_motifs_waterfall_files}
    python3 zip_results.py ~{meth_waterfall_trvz_out} ~{sep=" " trvz_meth_waterfall_files}
    python3 zip_results.py ~{repeat_reads_out} ~{sep=" " reads_overlapping_repeats} ~{sep=" " indices_overlapping_repeats}
    python3 zip_results.py ~{vcfs_out} ~{sep=" " vcfs}
    python3 zip_results.py ~{spanning_bams_out} ~{sep=" " spanning_bams} ~{sep=" " spanning_indices}
  >>>
  Int total_mem_mb = 4096 + add_memory_mb
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File trvz_motifs_allele = "${motifs_allele_trvz_out}"
    File trvz_meth_allele = "${meth_allele_trvz_out}"
    File trvz_motifs_waterfall = "${motifs_waterfall_trvz_out}"
    File trvz_meth_waterfall = "${meth_waterfall_trvz_out}"
    File repeat_reads = "${repeat_reads_out}"
    File trgt_vcfs = "${vcfs_out}"
    File trgt_spannings = "${spanning_bams_out}"
  }
}

workflow pb_puretarget_re_panel_v2 {
  input {
    # SMRT Link params
    Array[File] hifi_reads
    Array[File]? fail_reads
    File reference_fasta
    File reference_fasta_fai
    File target_bed
    File? karyotypes_csv
    
    # PureTarget repeat expansion params
    String boxplots_target_order = "bedfile"

    Int add_memory_mb = 0

    Int nproc = 8
    # chunking is based on number of samples only
    Int max_nchunks = 1
    String log_level = "INFO"
    String tmp_dir = "/tmp"
    String docker_smrttools = "642467479567.dkr.ecr.us-west-2.amazonaws.com/smrtlink-tropos-dev/smrttools:13.2.0.SNAPSHOT219443"
  }
  #File targets_file = select_first([target_bed, eid_bedfile])

  call collect_inputs {
    input:
      hifi_reads = hifi_reads,
      fail_reads = fail_reads,
      karyotypes_csv = karyotypes_csv,
      add_memory_mb = add_memory_mb,
      nproc = nproc,
      log_level = log_level,
      docker_smrttools = docker_smrttools
  }

  String PBMM2_OVERRIDES = "-N 1 --unmapped"

  scatter (i_chunk in range(length(collect_inputs.chunks))) {
    File unmapped_bam = collect_inputs.chunks[i_chunk]
    String sample_name = collect_inputs.sample_names[i_chunk]
    String sample_karyotype = collect_inputs.sample_karyotypes[i_chunk]

    call pbmm2_align_hifi {
      input:
        unmapped = unmapped_bam,
        reference = reference_fasta,
        base_memory_mb = add_memory_mb,
        biosample_name = sample_name,
        pbmm2_overrides = PBMM2_OVERRIDES,
        log_level = log_level,
        tmp_dir = tmp_dir,
        nproc = nproc,
        docker_smrttools = docker_smrttools
    }

    call get_reads_overlapping_repeats {
      input:
        mapped_bam = pbmm2_align_hifi.mapped_bam,
        mapped_bam_bai = pbmm2_align_hifi.mapped_bam_bai,
        target_bed =  target_bed,
        sample_name =  sample_name,
        docker_smrttools = docker_smrttools
    }

    call trgt_genotype as trgt {
      input:
        mapped_bam = pbmm2_align_hifi.mapped_bam,
        mapped_bam_bai = pbmm2_align_hifi.mapped_bam_bai,
        reference = reference_fasta,
        reference_index = reference_fasta_fai,
        target_bed = target_bed,
        sample_name = sample_name,
        sample_karyotype = sample_karyotype,
        tmp_dir = tmp_dir,
        nproc = nproc,
        docker_smrttools = docker_smrttools
    }

   
    # call all 4 combinations of trvz plots: (repeat, methylation) x (allele, waterfall)
    call trgt_plot as trvz_motifs_allele {
      input:
        reference = reference_fasta,
        reference_index = reference_fasta_fai,
        target_bed = target_bed,
        vcf = trgt.vcf,
        spanning = trgt.spanning_bam,
        spanning_index = trgt.spanning_index,
        sample_name = sample_name,
        methylation = false,
        waterfall = false,
        docker_smrttools = docker_smrttools
    }

    call trgt_plot as trvz_meth_allele {
      input:
        reference = reference_fasta,
        reference_index = reference_fasta_fai,
        target_bed = target_bed,
        vcf = trgt.vcf,
        spanning = trgt.spanning_bam,
        spanning_index = trgt.spanning_index,
        sample_name = sample_name,
        methylation = true,
        waterfall = false,
        docker_smrttools = docker_smrttools
    }

    call trgt_plot as trvz_motifs_waterfall {
      input:
        reference = reference_fasta,
        reference_index = reference_fasta_fai,
        target_bed = target_bed,
        vcf = trgt.vcf,
        spanning = trgt.spanning_bam,
        spanning_index = trgt.spanning_index,
        sample_name = sample_name,
        methylation = false,
        waterfall = true,
        docker_smrttools = docker_smrttools
    }

    call trgt_plot as trvz_meth_waterfall {
      input:
        reference = reference_fasta,
        reference_index = reference_fasta_fai,
        target_bed = target_bed,
        vcf = trgt.vcf,
        spanning = trgt.spanning_bam,
        spanning_index = trgt.spanning_index,
        sample_name = sample_name,
        methylation = true,
        waterfall = true,
        docker_smrttools = docker_smrttools
    }
  }

  call puretarget_qc {
    input:
      ref_fasta = reference_fasta,
      target_bed = target_bed,
      vcfs = trgt.vcf,
      sample_names = collect_inputs.sample_names,
      mapped_bams = pbmm2_align_hifi.mapped_bam,
      spanning_bams = trgt.spanning_bam,
      add_memory_mb = add_memory_mb,
      docker_smrttools = docker_smrttools
  }

  Array[File] combined_reads = flatten(select_all([hifi_reads, fail_reads]))
  call pbreports_target_enrichment_puretarget {
    input:
      demuxed_ccs = combined_reads,
      target_bed = target_bed,
      puretarget_qc_report = puretarget_qc.report,
      mapped_bams = pbmm2_align_hifi.mapped_bam,
      mapped_bam_pbis = pbmm2_align_hifi.mapped_bam_pbi,
      boxplots_target_order = boxplots_target_order,
      pad_bed_regions_bp = 0,
      add_memory_mb = add_memory_mb,
      log_level = log_level,
      docker_smrttools = docker_smrttools
  }

  call collect_outputs {
    input:
      trvz_motifs_allele_files = trvz_motifs_allele.images,
      trvz_meth_allele_files = trvz_meth_allele.images,
      trvz_motifs_waterfall_files = trvz_motifs_waterfall.images,
      trvz_meth_waterfall_files = trvz_meth_waterfall.images,
      reads_overlapping_repeats = get_reads_overlapping_repeats.repeats_reads,
      indices_overlapping_repeats = get_reads_overlapping_repeats.repeats_index,
      vcfs = trgt.vcf,
      spanning_bams = trgt.spanning_bam,
      spanning_indices = trgt.spanning_index,
      add_memory_mb = add_memory_mb,
      docker_smrttools = docker_smrttools
  }

  output {
    File vcf = collect_outputs.trgt_vcfs
    File repeats = target_bed
    File spanning = collect_outputs.trgt_spannings
    File images_motifs_allele = collect_outputs.trvz_motifs_allele
    File images_meth_allele = collect_outputs.trvz_meth_allele
    File images_motifs_waterfall = collect_outputs.trvz_motifs_waterfall
    File images_meth_waterfall = collect_outputs.trvz_meth_waterfall
    File reads_overlapping_repeats = collect_outputs.repeat_reads
    File genotype = puretarget_qc.genotype
    File report_target_enrichment = pbreports_target_enrichment_puretarget.report
    Array[File?] report_target_enrichment_resources = pbreports_target_enrichment_puretarget.plot_pngs
    File sample_summary_csv = pbreports_target_enrichment_puretarget.summary_csv
  }

  meta {
    name: "PureTarget repeat expansion"
    description: "PureTarget repeat expansion pipeline to identify tandem repeat expansions"
    tags: "analysis auto-analysis trgt tandem repeat puretarget native"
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
      name: "Reference Genome",
      uuid: "ba3866bf-2aba-7c99-0570-0d6709174e4a",
      fileTypeId: "PacBio.DataSet.ReferenceSet",
      fieldNames: ["reference_fasta", "reference_fasta_fai"]
    }
    eid_bedfile: {
      name: "Target and repeat definitions",
      fileTypeId: "PacBio.DataSet.BedSet",
      uuid: "4c7890b8-275b-4828-a559-9ec8aba73b7a",
      fieldNames: ["target_bed"]
    }
    target_bed: {
      name: "Target and repeat definitions BED file",
      hidden: true,
      advanced: true,
      required: false,
      fileTypeId: "PacBio.FileTypes.bed"
    }
    boxplots_target_order: {
      name: "Target order in boxplots",
      choices: ["bedfile", "alpha", "coord", "coverage"],
      choiceLabels: ["BED order", "Alphabetical", "Genomic coordinate", "Mean coverage"],
      description: "Sort order of targets in the report boxplots; default is to use the order they appear in the BED file",
      advanced: true
    }
    karyotypes_csv: {
      name: "Sample karyotypes",
      description: "XX or XY sample karyotype. Ploidy is considered when genotyping X-chromosome repeats. CSV header should be 'biosample,karyotype', followed by one sample and karyotype per line. Default is XX for unlisted samples.",
      advanced: true,
      required: false,
      fileTypeId: "PacBio.FileTypes.csv"
    }
    add_memory_mb: {
      name: "Add Task Memory (MB)",
      description: "Increasing this number allocates extra memory per task when submitting jobs to the compute backend."
    }
    repeats: {
      fileTypeId: "PacBio.FileTypes.txt",
      name: "Input - Target BED file used in run"
    }
    vcf: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "VCF files"
    }   
    spanning: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "TRGT spanning BAM"
    }   
    images_motifs_allele: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "TRGT plots motifs-allele"
    }
    images_meth_allele: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "TRGT plots meth-allele"
    }
    images_motifs_waterfall: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "TRGT plots motifs-waterfall"
    }
    images_meth_waterfall: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "TRGT plots meth-waterfall"
    }
    reads_overlapping_repeats: {
      fileTypeId: "PacBio.FileTypes.zip",
      name: "Mapped BAM"
    }
    genotype: {
      fileTypeId: "PacBio.FileTypes.csv",
      name: "Repeat expansion genotypes"
    }
    report_target_enrichment: {
      hidden: true,
      fileTypeId: "PacBio.FileTypes.JsonReport",
      name: "QC - Target Enrichment Report"
    }
    report_puretarget: {
      hidden: true,
      fileTypeId: "PacBio.FileTypes.JsonReport",
      name: "QC - PureTarget repeat expansion Report"
    }
    sample_summary_csv: {
      fileTypeId: "PacBio.FileTypes.csv",
      name: "Sample summary"
    }
  }
}
