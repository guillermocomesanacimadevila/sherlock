process SHERLOCK_REGIONLOCI {

    tag "${meta.id}_${meta.method}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "community.wave.seqera.io/library/python_polars_pip_liftover_sherlock-tools:34e6f89e7badd0a6"

    input:
    // meta: id (pair, e.g. AD_SCZ), method (hdll / lava), trait1, trait2,
    //       target_build (build of the QC files), ref_build (build of the block coordinates)
    tuple val(meta), path(results), path(qc1), path(qc2)
    path chain_file // ref_build -> target_build, or [] if the builds match

    output:
    // AD_SCZ.hdll.loci.tsv (one row per locus) -> SHERLOCK_CONSENSUSLOCI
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

    // ---- settings from conf/modules.config (--p-correction, --p-thresh, --min-coverage) ----
    def args = ''
    if (task.ext.args) {
        args = task.ext.args
    }

    // ---- output name (default = pair id, e.g. AD_SCZ) ----
    def prefix = meta.id
    if (task.ext.prefix) {
        prefix = task.ext.prefix
    }

    // ---- chain file: only needed when the block build differs from the QC build ----
    def optional = ''
    if (chain_file) {
        optional = "--chain-file ${chain_file}"
    }

    """
    sherlockRegionLoci.py \\
        --method        ${meta.method} \\
        --results       ${results} \\
        --trait1        ${meta.trait1} \\
        --trait2        ${meta.trait2} \\
        --qc1           ${qc1} \\
        --qc2           ${qc2} \\
        --target-build  ${meta.target_build} \\
        --ref-build     ${meta.ref_build} \\
        --out           ${prefix} \\
        ${optional} \\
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
