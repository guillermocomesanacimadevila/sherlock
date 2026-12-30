process SHERLOCK_SNPLOCI {

    tag "${meta.id}_${meta.method}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "community.wave.seqera.io/library/python_polars_pip_liftover_sherlock-tools:d10b66d5916c0f52"

    input:
    // meta: id (pair, e.g. AD_SCZ), method (conjfdr / pleio / mtag), trait1, trait2
    // clumps: PLINK2 .clumps from SHERLOCK_CLUMP (positions come from the QC files, not from it)
    tuple val(meta), path(clumps), path(qc1), path(qc2)

    output:
    // AD_SCZ.conjfdr.loci.tsv (one row per locus) -> SHERLOCK_CONSENSUSLOCI
    tuple val(meta), path("*.loci.tsv"),            emit: loci
    tuple val(meta), path("*.shared.tsv"),          emit: shared
    tuple val(meta), path("*.${meta.trait1}.tsv"),  emit: sumstats1
    tuple val(meta), path("*.${meta.trait2}.tsv"),  emit: sumstats2

    // sherlock-tools version -> pipeline_info
    tuple val("${task.process}"),
          val('sherlock-tools'),
          eval("pip show sherlock-tools | sed -n 's/^Version: //p'"),
          topic: versions,
          emit: versions_sherlock_tools

    // run unless modules.config sets ext.when = false
    when:
    task.ext.when == null || task.ext.when

    script:

    // ---- settings from conf/modules.config (--merge-kb) ----
    def args = ''
    if (task.ext.args) {
        args = task.ext.args
    }

    // ---- output name (default = pair id, e.g. AD_SCZ) ----
    def prefix = meta.id
    if (task.ext.prefix) {
        prefix = task.ext.prefix
    }

    """
    sherlockSnpLoci.py \\
        --method  ${meta.method} \\
        --clumps  ${clumps} \\
        --trait1  ${meta.trait1} \\
        --trait2  ${meta.trait2} \\
        --qc1     ${qc1} \\
        --qc2     ${qc2} \\
        --out     ${prefix} \\
        ${args}
    """

    // ---- stub: fake output for quick dry runs (-stub) ----
    stub:
    def prefix = meta.id
    if (task.ext.prefix) {
        prefix = task.ext.prefix
    }

    """
    touch ${prefix}.${meta.method}.loci.tsv
    touch ${prefix}.${meta.method}.shared.tsv
    touch ${prefix}.${meta.method}.${meta.trait1}.tsv
    touch ${prefix}.${meta.method}.${meta.trait2}.tsv
    """
}
