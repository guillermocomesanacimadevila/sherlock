process SHERLOCK_CONSENSUSLOCI {

    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "community.wave.seqera.io/library/python_polars_pip_liftover_sherlock-tools:d10b66d5916c0f52"

    input:
    // meta: id (pair, e.g. AD_SCZ), trait1, trait2
    // method_loci: every method's <pair>.<method>.loci.tsv for this pair (region + SNP methods)
    tuple val(meta), path(method_loci), path(qc1), path(qc2)

    output:
    // AD_SCZ.consensus.loci.tsv (one row per locus), .windows.tsv (one row per window) -> stage 6
    tuple val(meta), path("*.consensus.loci.tsv"),              emit: loci
    tuple val(meta), path("*.consensus.windows.tsv"),           emit: windows
    tuple val(meta), path("*.consensus.members.tsv"),           emit: members
    tuple val(meta), path("*.consensus.shared.tsv"),            emit: shared
    tuple val(meta), path("*.consensus.${meta.trait1}.tsv"),    emit: sumstats1
    tuple val(meta), path("*.consensus.${meta.trait2}.tsv"),    emit: sumstats2

    // loci/<locus_id>/<folder>/ : one folder per window, what coloc and fine-mapping run on
    // (missing when no method found anything, hence optional)
    tuple val(meta), path("loci"), optional: true,              emit: window_dirs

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

    // ---- settings from conf/modules.config (--merge-kb, --snp-methods) ----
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
    sherlockConsensusLoci.py \\
        --loci    ${method_loci} \\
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
    touch ${prefix}.consensus.loci.tsv
    touch ${prefix}.consensus.windows.tsv
    touch ${prefix}.consensus.members.tsv
    touch ${prefix}.consensus.shared.tsv
    touch ${prefix}.consensus.${meta.trait1}.tsv
    touch ${prefix}.consensus.${meta.trait2}.tsv

    mkdir -p loci/chr22_38904112_40411330/locus
    mkdir -p loci/chr22_38904112_40411330/peak1_merged
    touch loci/chr22_38904112_40411330/locus/chr22_38904112_40411330.info.tsv
    touch loci/chr22_38904112_40411330/locus/chr22_38904112_40411330.shared.tsv
    touch loci/chr22_38904112_40411330/locus/chr22_38904112_40411330.${meta.trait1}.tsv
    touch loci/chr22_38904112_40411330/locus/chr22_38904112_40411330.${meta.trait2}.tsv
    touch loci/chr22_38904112_40411330/peak1_merged/chr22_39549786_39695542.info.tsv
    touch loci/chr22_38904112_40411330/peak1_merged/chr22_39549786_39695542.shared.tsv
    touch loci/chr22_38904112_40411330/peak1_merged/chr22_39549786_39695542.${meta.trait1}.tsv
    touch loci/chr22_38904112_40411330/peak1_merged/chr22_39549786_39695542.${meta.trait2}.tsv
    """
}
