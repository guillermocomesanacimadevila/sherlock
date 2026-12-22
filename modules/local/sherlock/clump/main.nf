process SHERLOCK_CLUMP {

    tag "${meta.id}_${meta.method}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "community.wave.seqera.io/library/plink2:2.00a5.10--223badfc86e2b6e6"

    input:
    // meta: id (pair, e.g. AD_SCZ), method (conjfdr / pleio / mtag_AD / mtag_SCZ),
    //       p_field (column to clump on), p_thresh (lead SNP threshold)
    tuple val(meta), path(results)
    path ref_panel // 1000G PLINK panel: [ .bed, .bim, .fam ]

    output:
    // AD_SCZ.conjfdr.clumps (one row per lead SNP + its members in SP2) -> SHERLOCK_SNPLOCI
    tuple val(meta), path("*.clumps"), emit: clumps
    tuple val(meta), path("*.log"),    emit: log

    // PLINK2 version -> pipeline_info
    tuple val("${task.process}"),
          val('plink2'),
          eval("plink2 --version 2>&1 | sed 's/^PLINK v//; s/ 64.*\$//'"),
          topic: versions,
          emit: versions_plink2

    // run unless modules.config sets ext.when = false
    when:
    task.ext.when == null || task.ext.when

    script:

    // ---- settings from conf/modules.config (--clump-r2, --clump-kb, --clump-p2) ----
    def args = ''
    if (task.ext.args) {
        args = task.ext.args
    }

    // ---- output name (default = pair + method, e.g. AD_SCZ.conjfdr) ----
    def prefix = "${meta.id}.${meta.method}"
    if (task.ext.prefix) {
        prefix = task.ext.prefix
    }

    """
    # panel prefix from the .bed file name
    panel=\$(ls *.bed | sed 's/\\.bed\$//')

    plink2 \\
        --bfile           \$panel \\
        --clump           ${results} \\
        --clump-id-field  SNP \\
        --clump-p-field   ${meta.p_field} \\
        --clump-p1        ${meta.p_thresh} \\
        --threads         ${task.cpus} \\
        --memory          ${task.memory.toMega()} \\
        --out             ${prefix} \\
        ${args}

    # no SNP under p_thresh -> PLINK writes no .clumps: write an empty one (0 loci, not an error)
    if [ ! -f ${prefix}.clumps ]; then
        printf "#CHROM\\tPOS\\tID\\tP\\tTOTAL\\tNONSIG\\tS0.05\\tS0.01\\tS0.001\\tS0.0001\\tSP2\\n" > ${prefix}.clumps
    fi
    """

    // ---- stub: fake output for quick dry runs (-stub) ----
    stub:
    def prefix = "${meta.id}.${meta.method}"
    if (task.ext.prefix) {
        prefix = task.ext.prefix
    }

    """
    touch ${prefix}.clumps
    touch ${prefix}.log
    """
}
