#!/usr/bin/env nextflow

process DNASCENT_INDEX {
    tag "${sample}"
    publishDir "${params.outdir}/index", mode: 'copy'

    input:
    tuple val(sample), path(pod5_dir)

    output:
    tuple val(sample), path("${sample}_index.dnascent")

    script:
    """
    DNAscent index -f ${pod5_dir} -o ${sample}_index.dnascent
    """

    stub:
    """
    touch ${sample}_index.dnascent
    """
}

process BASECALL {
    tag "${sample}"
    label 'gpu'
    publishDir "${params.outdir}/basecalling", mode: 'copy'

    input:
    tuple val(sample), path(pod5_dir)

    output:
    tuple val(sample), path("${sample}.bam")

    script:
    """
    dorado basecaller ${params.dorado_model} --emit-moves --device cuda:all ${pod5_dir}/ > ${sample}.bam
    """

    stub:
    """
    touch ${sample}.bam
    """
}

process REMOVE_ADAPTOR_SPLIT_READS {
    tag "${sample}"
    publishDir "${params.outdir}/dorado_split", mode: 'copy'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path("${sample}.no_adaptorSplit.bam")

    script:
    // Reads carrying a pi tag were already split by dorado during basecalling;
    // split_reads_at_motif.py refuses them, since its fragments carry a pi tag of their own.
    """
    samtools view -e '![pi]' -@ ${task.cpus} -b -o ${sample}.no_adaptorSplit.bam ${bam}
    """

    stub:
    """
    touch ${sample}.no_adaptorSplit.bam
    """
}

process SPLIT_AT_MOTIF {
    tag "${sample}"
    publishDir "${params.outdir}/dorado_split", mode: 'copy'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path("${sample}.split.bam"), emit: bam
    path "${sample}.split_coords.parquet", emit: coords

    script:
    """
    split_reads_at_motif.py \\
        -i ${bam} \\
        -o ${sample}.split.bam \\
        -s ${params.split_point} \\
        -m ${params.split_motif} \\
        --min-fragment-length ${params.min_fragment_length} \\
        --sidecar-parquet ${sample}.split_coords.parquet \\
        -t ${task.cpus}
    """

    stub:
    """
    touch ${sample}.split.bam ${sample}.split_coords.parquet
    """
}

process ALIGN {
    tag "${sample}"

    input:
    tuple val(sample), path(bam)
    path reference

    output:
    tuple val(sample), path("${sample}.split.align.unsorted.bam")

    script:
    """
    dorado aligner ${reference} -t ${task.cpus} --mm2-opts "-Y -x map-ont" ${bam} > ${sample}.split.align.unsorted.bam
    """

    stub:
    """
    touch ${sample}.split.align.unsorted.bam
    """
}

process FILTER_SORT {
    tag "${sample}"
    publishDir "${params.outdir}/dorado_split", mode: 'copy'

    input:
    tuple val(sample), path(bam)
    path regions_bed

    output:
    tuple val(sample), path("${sample}.split.align.bam")

    script:
    // The reheader step replaces the SM field of every @RG line with the sample ID.
    // Reads outside regions_bed (e.g. decoy contigs), below min_mapq, or
    // unmapped/secondary/supplementary (0x904) are dropped.
    """
    samtools reheader -c 'sed "/^@RG/ s/\\tSM:[^\\t]*//; /^@RG/s/\$/\\tSM:${sample}/"' ${bam} \\
    | samtools view -L ${regions_bed} -u -q ${params.min_mapq} -F 0x904 - \\
    | samtools sort -@ ${task.cpus} -o ${sample}.split.align.bam -
    """

    stub:
    """
    touch ${sample}.split.align.bam
    """
}

process DNASCENT_DETECT {
    tag "${sample}"
    label 'gpu'
    publishDir "${params.outdir}/dorado_split", mode: 'copy'

    input:
    // pod5_dir is staged alongside the index because the index refers to the
    // pod5 files by the path they had when DNASCENT_INDEX ran.
    tuple val(sample), path(bam), path(index), path(pod5_dir)
    path reference

    output:
    tuple val(sample), path("${sample}.split.align.mod.bam")

    script:
    """
    DNAscent detect \\
        -l ${params.min_read_length} \\
        -q ${params.min_mapq} \\
        -t ${task.cpus} \\
        --GPU 0 \\
        -b ${bam} \\
        -r ${reference} \\
        -i ${index} \\
        -o ${sample}.split.align.mod.bam
    """

    stub:
    """
    touch ${sample}.split.align.mod.bam
    """
}

workflow {
    def missing = ['pod5_dir', 'reference', 'regions_bed'].findAll { name -> !params[name] }
    if (missing) {
        error "Missing required parameter(s): ${missing.collect { name -> '--' + name }.join(', ')}"
    }

    // One subdirectory of pod5 files per sample; --samples restricts which ones run.
    pod5_dirs = params.samples
        ? channel.fromList(params.samples.tokenize(','))
            .map { sample -> tuple(sample, file("${params.pod5_dir}/${sample}", type: 'dir', checkIfExists: true)) }
        : channel.fromPath("${params.pod5_dir}/*", type: 'dir')
            .map { dir -> tuple(dir.name, dir) }

    reference = file(params.reference, checkIfExists: true)

    DNASCENT_INDEX(pod5_dirs)
    BASECALL(pod5_dirs)
    REMOVE_ADAPTOR_SPLIT_READS(BASECALL.out)
    SPLIT_AT_MOTIF(REMOVE_ADAPTOR_SPLIT_READS.out)
    ALIGN(SPLIT_AT_MOTIF.out.bam, reference)
    FILTER_SORT(ALIGN.out, file(params.regions_bed, checkIfExists: true))
    DNASCENT_DETECT(
        FILTER_SORT.out.join(DNASCENT_INDEX.out).join(pod5_dirs),
        reference
    )
}
