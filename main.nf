nextflow.enable.dsl = 2

process BUILD_SALMON_INDEX {
    storeDir "${projectDir}/data/raw/salmon_index"

    output:
    path "index_dir", emit: index

    script:
    """
    wget -q ${params.transcriptome} -O transcripts.fa.gz
    salmon index -t transcripts.fa.gz -i index_dir --gencode -p ${task.cpus}
    """
}

process FETCH_SRA_SUBSAMPLE {
    tag "${sample_id} (${sra_id})"

    input:
    tuple val(sample_id), val(sra_id), val(condition), val(geo_series), val(tissue)

    output:
    tuple val(sample_id), val(condition), val(geo_series), path("${sra_id}_1.fastq.gz"), path("${sra_id}_2.fastq.gz"), emit: reads

    script:
    """
    fastq-dump -X ${params.subsample_n} --split-files --gzip ${sra_id}
    """
}

process SALMON_QUANT {
    tag "${sample_id} [${condition}]"
    publishDir "${params.outdir}/salmon", mode: 'copy'

    input:
    tuple val(sample_id), val(condition), val(geo_series), path(read1), path(read2)
    path index_dir

    output:
    tuple val(sample_id), val(condition), val(geo_series), path("${sample_id}"), emit: quant_dir

    script:
    """
    salmon quant -i ${index_dir} -l A \
        -1 ${read1} -2 ${read2} \
        -p ${task.cpus} --validateMappings \
        -o ${sample_id}
    """
}

workflow {
    // 1. Read samplesheet.csv, skip header, and create a tuple channel per sample
    samples_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample_id, row.sra_accession, row.condition, row.geo_series, row.tissue) }

    // 2. Build (or load cached) human transcriptome index
    BUILD_SALMON_INDEX()

    // 3. Stream 500k paired reads per SRA accession
    FETCH_SRA_SUBSAMPLE(samples_ch)

    // 4. Quantify transcript isoforms with Salmon
    SALMON_QUANT(FETCH_SRA_SUBSAMPLE.out.reads, BUILD_SALMON_INDEX.out.index)
}
