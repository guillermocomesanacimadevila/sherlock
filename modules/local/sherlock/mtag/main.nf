process SHERLOCK_MTAG {
    tag "${meta1.id}_${meta2.id}"
    label 'process_medium'

    container "ghcr.io/guillermocomesanacimadevila/sherlock-mtag:1.0.8-9e17f3c"

    input:
    tuple val(meta1), path(sumstats1), val(meta2), path(sumstats2)
    path ldsc_ref // eur_w_ld_chr folder (same as the rg step's params.ldsc_ref)

    output:
    // AD_SCZ.mtag.all.tsv  (all SNPs, both traits side by side)
    // AD_SCZ.mtag.pass.tsv (mtag_pval < --mtag_thresh in trait1 / trait2 / both -> loci step)
    tuple val(meta1), val(meta2), path("*.mtag.all.tsv"),  emit: mtag_all
    tuple val(meta1), val(meta2), path("*.mtag.pass.tsv"), emit: mtag_pass

    // MTAG's own log (max FDR, GWAS-equivalent N) + sigma/omega/FDR matrices
    tuple val(meta1), val(meta2), path("*.mtag.log"),      emit: mtag_log
    tuple val(meta1), val(meta2), path("*.mtag_{sigma_hat,omega_hat,fdr_mat,prob_grid}.txt"), emit: extra

    // script stdout (Z files + MTAG progress + hit counts)
    tuple val(meta1), val(meta2), path("*_mtag.log"),      emit: log

    // MTAG version -> pipeline_info (only old git tag upstream -> mtag.py version + pinned commit)
    tuple val("${task.process}"),
          val('mtag'),
          val('1.0.8-9e17f3c'),
          topic: versions,
          emit: versions_mtag

    // run unless modules.config sets ext.when = false
    when:
    task.ext.when == null || task.ext.when

    script:

    // ---- no conda build for MTAG ----
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("SHERLOCK_MTAG: MTAG is not on conda. Use -profile docker or singularity.")
    }

    // ---- settings from conf/modules.config (--mtag_thresh) ----
    def args = ''
    if (task.ext.args) {
        args = task.ext.args
    }

    // ---- output name (default = pair id, e.g. AD_SCZ) ----
    def prefix = "${meta1.id}_${meta2.id}"
    if (task.ext.prefix) {
        prefix = task.ext.prefix
    }

    """
    # keep python prints in order with MTAG's output in the log
    export PYTHONUNBUFFERED=1

    sherlockMTAG.py \\
        --trait1          ${meta1.id} \\
        --trait2          ${meta2.id} \\
        --trait1_sumstats ${sumstats1} \\
        --trait2_sumstats ${sumstats2} \\
        --ldsc_ref        ${ldsc_ref} \\
        --n_cores         ${task.cpus} \\
        --out             ${prefix} \\
        ${args} \\
        > ${prefix}_mtag.log 2>&1
    """

    // ---- stub: fake output for quick dry runs (-stub) ----
    stub:
    def prefix = "${meta1.id}_${meta2.id}"
    if (task.ext.prefix) {
        prefix = task.ext.prefix
    }

    """
    touch ${prefix}.mtag.all.tsv
    touch ${prefix}.mtag.pass.tsv
    touch ${prefix}.mtag.log
    touch ${prefix}.mtag_sigma_hat.txt
    touch ${prefix}.mtag_omega_hat.txt
    touch ${prefix}.mtag_fdr_mat.txt
    touch ${prefix}.mtag_prob_grid.txt
    touch ${prefix}_mtag.log
    """
}
