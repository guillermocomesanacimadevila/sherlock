/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_sherlock_pipeline'
include { SHERLOCK_QC            } from '../modules/local/sherlock/qc'
include { SHERLOCK_MUNGE         } from '../modules/local/sherlock/munge'
include { SHERLOCK_LDSC          } from '../modules/local/sherlock/ldsc'
include { SHERLOCK_HDL           } from '../modules/local/sherlock/hdl'
include { SHERLOCK_HDLL          } from '../modules/local/sherlock/hdll'
include { SHERLOCK_LAVA          } from '../modules/local/sherlock/lava'
include { SHERLOCK_CONJFDR       } from '../modules/local/sherlock/conjfdr'
include { SHERLOCK_PLEIO         } from '../modules/local/sherlock/pleio'
include { SHERLOCK_MTAG          } from '../modules/local/sherlock/mtag'
include { SHERLOCK_CLUMP         } from '../modules/local/sherlock/clump'
include { SHERLOCK_REGIONLOCI    } from '../modules/local/sherlock/regionloci' 
include { SHERLOCK_SNPLOCI       } from '../modules/local/sherlock/snploci'
include { SHERLOCK_CONSENSUSLOCI } from '../modules/local/sherlock/consensusloci'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// [ id1, id2 ] per pair + [ meta, sumstats ] per trait  ->  [ meta1, sumstats1, meta2, sumstats2 ] per pair
def pairFiles(ch_pairs, ch_files) {
    def ch_by_id = ch_files.map { meta, sumstats -> [ meta.id, meta, sumstats ] }
    return ch_pairs
        .combine(ch_by_id, by: 0)                                                    // match trait 1
        .map { _id1, id2, meta1, sumstats1 -> [ id2, meta1, sumstats1 ] }
        .combine(ch_by_id, by: 0)                                                    // match trait 2
        .map { _id2, meta1, sumstats1, meta2, sumstats2 -> [ meta1, sumstats1, meta2, sumstats2 ] }
}

workflow SHERLOCK {

    take:
    ch_traits // channel: [ meta, sumstats ], one per trait
    ch_pairs  // channel: [ id1, id2 ], one per trait pair
    outdir

    main:

    def ch_versions = channel.empty()

    //
    // QC
    //

    // check liftover setup before running
    if (params.chain_file) {

        def chain_name = file(params.chain_file).name
        def expected   = 'ToHg38'
        if (params.target_build == 'GRCh37') {
            expected = 'ToHg19'
        }

        if (!chain_name.contains(expected)) {
            log.warn "chain_file '${chain_name}' doesn't look like a liftover to ${params.target_build} (expected '*${expected}*'). Check it's the right direction."
        }
    }

    ch_traits
        .map { meta, sumstats  ->
            if (meta.build != params.target_build && !params.chain_file) {
                error("${meta.id} is ${meta.build} but target_build is ${params.target_build}: set chain_file in params.yaml for liftover.")
            }
            [ meta, sumstats ]
        }
        .set { ch_gwas }

    // chain file for the module: [] = none
    def ch_chain = channel.value([])
    if (params.chain_file) {
        ch_chain = channel.value(file(params.chain_file, checkIfExists: true))
    }

    SHERLOCK_QC(ch_gwas, ch_chain)

    //
    // GENETIC CORRELATION (rg)
    //

    def steps      = params.steps.tokenize(',')
    def rg_methods = params.rg_methods.tokenize(',')

    // munged sumstats + rg results, stay empty if rg (or that method) isn't run
    def ch_munged  = channel.empty()
    def ch_ldsc    = channel.empty()
    def ch_hdl     = channel.empty()
    def ch_hdll    = channel.empty()
    def ch_lava    = channel.empty()
    def ch_conjfdr = channel.empty()
    def ch_pleio   = channel.empty()
    def ch_mtag    = channel.empty()
    def ch_conjfdr_all = channel.empty()
    def ch_pleio_all   = channel.empty()
    def ch_mtag_all    = channel.empty()
    def ch_clumps      = channel.empty()
    def ch_region_loci = channel.empty()
    def ch_snp_loci    = channel.empty()
    def ch_consensus_loci    = channel.empty()
    def ch_consensus_windows = channel.empty()
    // def ch_coloc
    // def ch_pwcoco
    // def ch_susie (in/out-sample)
    // def ch_finemap
    // def ch_magma
    // def ch_map_nearby_genes
    // def ch_prep_fuma_export
    // def ch_qtl_loci
    // def ch_bulk_cis_mr
    // def ch_sc_cis_mr
    // def ch_bulk_smr
    // def ch_sc_smr
    // def ch_hyprcoloc
    // def ch_pwcoco_qtl
    // def ch_triangulate_xqtl_coloc
    // def ch_susie_qtl
    // def ch_finemap_qtl
    // def ch_polyfun
    // def ch_triangulate_xqtl_finemapping
    // def ch_harmonise_outputs (we'll see abt this one cos we might need a 'harmonise_outputs' for each subgroup of channels)
    // def ch_html_report

    if (steps.contains('rg')) {

        // ---- LDSC: munge -> rg, needs hm3 + ldsc_ref ----
        if (rg_methods.contains('ldsc')) {

            if (!params.hm3) {
                error("rg_methods includes 'ldsc' but hm3 is not set: add the HapMap3 SNP list (w_hm3.snplist) to params.yaml.")
            }
            if (!params.ldsc_ref) {
                error("rg_methods includes 'ldsc' but ldsc_ref is not set: add the LD score folder (eur_w_ld_chr/) to params.yaml.")
            }
            def ch_hm3      = channel.value(file(params.hm3, checkIfExists: true))
            def ch_ldsc_ref = channel.value(file(params.ldsc_ref, checkIfExists: true))

            SHERLOCK_MUNGE(SHERLOCK_QC.out.sumstats, ch_hm3)
            ch_munged = SHERLOCK_MUNGE.out.sumstats

            // one tuple per pair: [ meta1, sumstats1, meta2, sumstats2 ] (trait names sorted, e.g. AD, SCZ)
            pairFiles(ch_pairs, ch_munged).set { ch_pair_munged }

            SHERLOCK_LDSC(ch_pair_munged, ch_ldsc_ref)
            ch_ldsc = SHERLOCK_LDSC.out.results
        }

        // ---- HDL: reads QC output directly (no munge), needs hdl_ref ----
        if (rg_methods.contains('hdl')) {

            if (!params.hdl_ref) {
                error("rg_methods includes 'hdl' but hdl_ref is not set: add the HDL panel folder to params.yaml, or set rg_methods: ldsc to skip HDL.")
            }
            def ch_hdl_ref = channel.value(file(params.hdl_ref, checkIfExists: true))

            // same pairing as LDSC, but on the QC'd sumstats
            pairFiles(ch_pairs, SHERLOCK_QC.out.sumstats).set { ch_pair_qc }

            SHERLOCK_HDL(ch_pair_qc, ch_hdl_ref)
            ch_hdl = SHERLOCK_HDL.out.results
        }
    }

    //
    // LOCAL GENETIC CORRELATION (lrg)
    //

    def lrg_methods = params.lrg_methods.tokenize(',')

    if (steps.contains('lrg')) {

        // one tuple per pair on the QC'd sumstats (shared by HDL-L and LAVA)
        def ch_pair_qc_lrg = pairFiles(ch_pairs, SHERLOCK_QC.out.sumstats)

        // ---- HDL-L: reads QC output directly (no munge), needs hdll_ref ----
        if (lrg_methods.contains('hdll')) {

            if (!params.hdll_ref) {
                error("lrg_methods includes 'hdll' but hdll_ref is not set: add the HDL-L reference folder (with LD.path/ and bim.path/) to params.yaml.")
            }
            def ch_hdll_ref = channel.value(file(params.hdll_ref, checkIfExists: true))

            SHERLOCK_HDLL(ch_pair_qc_lrg, ch_hdll_ref)
            ch_hdll = SHERLOCK_HDLL.out.results
        }

        // ---- LAVA: reads QC output directly (no munge), needs lava_loci, lava_ref ----
        if (lrg_methods.contains('lava')) {

            if (!params.lava_ref) {
                error("lrg_methods includes 'lava' but lava_ref is not set: add the LAVA reference folder (with <prefix>_chr*.bcor/.info files, e.g. lava-ukb-v1.1) to params.yaml.")
            }

            if (!params.lava_loci) {
                error("lrg_methods includes 'lava' but lava_loci is not set: add the LAVA locus file (LOC CHR START STOP, same build as lava_ref, e.g. blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile) to params.yaml.")
            }

            def ch_lava_ref  = channel.value(file(params.lava_ref,  checkIfExists: true))
            def ch_lava_loci = channel.value(file(params.lava_loci, checkIfExists: true))

            // sherlock lava
            SHERLOCK_LAVA(
                ch_pair_qc_lrg,
                ch_lava_ref,
                ch_lava_loci
            )
            ch_lava = SHERLOCK_LAVA.out.bivar
        }
    }

    //
    // PLEIOTROPY (pleio)
    //

    def pleio_methods = params.pleio_methods.tokenize(',')

    if (steps.contains('pleio')) {

        // one tuple per pair on the QC'd sumstats (shared by conjFDR, PLEIO and MTAG)
        def ch_pair_qc_pleio = pairFiles(ch_pairs, SHERLOCK_QC.out.sumstats)

        // ----- conjFDR
        if (pleio_methods.contains('conjfdr')) {

            if (!params.conjfdr_ref) {
                error("pleio_methods includes 'conjfdr' but conjfdr_ref is not set: add the cfdr.pleio reference folder (with all_chr_perVariant.rds and chr01..22_LDpairs.rds, unzipped genref.zip from Zenodo 5750318) to params.yaml.")
            }

            def ch_conjfdr_ref = channel.value(file(params.conjfdr_ref, checkIfExists: true))

            // execute conjFDR module
            SHERLOCK_CONJFDR(
                ch_pair_qc_pleio,
                ch_conjfdr_ref
            )
            ch_conjfdr     = SHERLOCK_CONJFDR.out.cfdr_pass
            ch_conjfdr_all = SHERLOCK_CONJFDR.out.cfdr_all
        }

        // ----- PLEIO
        if (pleio_methods.contains('pleio')) {

            if (!params.ldsc_ref) {
                error("pleio_methods includes 'pleio' but ldsc_ref is not set: add the LD score folder (eur_w_ld_chr/) to params.yaml, or set pleio_methods: conjfdr to skip PLEIO.")
            }

            def ch_ldsc_ref = channel.value(file(params.ldsc_ref, checkIfExists: true))

            // cc traits need pop_prev (PLEIO liability scale), else NaN effect sizes
            ch_pair_qc_pleio
                .map { meta1, sumstats1, meta2, sumstats2 ->
                    if (meta1.trait_type == 'cc' && !meta1.pop_prev) {
                        error("PLEIO: ${meta1.id} is cc but pop_prev is empty: add pop_prev to gwas_pair.csv, or set pleio_methods: conjfdr to skip PLEIO.")
                    }
                    if (meta2.trait_type == 'cc' && !meta2.pop_prev) {
                        error("PLEIO: ${meta2.id} is cc but pop_prev is empty: add pop_prev to gwas_pair.csv, or set pleio_methods: conjfdr to skip PLEIO.")
                    }
                    [ meta1, sumstats1, meta2, sumstats2 ]
                }
                .set { ch_pair_qc_pleio_checked }

            // execute pleio
            SHERLOCK_PLEIO(
                ch_pair_qc_pleio_checked,
                ch_ldsc_ref
            )
            ch_pleio     = SHERLOCK_PLEIO.out.pleio_pass
            ch_pleio_all = SHERLOCK_PLEIO.out.pleio_all
        }

        // ----- MTAG
        if (pleio_methods.contains('mtag')) {

            if (!params.ldsc_ref) {
                error("pleio_methods includes 'mtag' but ldsc_ref is not set: add the LD score folder (eur_w_ld_chr/) to params.yaml, or set pleio_methods: conjfdr,pleio to skip MTAG.")
            }

            def ch_ldsc_ref = channel.value(file(params.ldsc_ref, checkIfExists: true))

            // MTAG needs allele frequencies (FRQ), which QC only writes if freq_col is set
            ch_pair_qc_pleio
                .map { meta1, sumstats1, meta2, sumstats2 ->
                    if (!meta1.freq_col) {
                        error("MTAG: ${meta1.id} has no freq_col: add freq_col to gwas_pair.csv, or set pleio_methods: conjfdr,pleio to skip MTAG.")
                    }
                    if (!meta2.freq_col) {
                        error("MTAG: ${meta2.id} has no freq_col: add freq_col to gwas_pair.csv, or set pleio_methods: conjfdr,pleio to skip MTAG.")
                    }
                    [ meta1, sumstats1, meta2, sumstats2 ]
                }
                .set { ch_pair_qc_mtag_checked }

            // execute mtag
            SHERLOCK_MTAG(
                ch_pair_qc_mtag_checked,
                ch_ldsc_ref
            )
            ch_mtag     = SHERLOCK_MTAG.out.mtag_pass
            ch_mtag_all = SHERLOCK_MTAG.out.mtag_all
        }
    }

    //
    // LOCI (loci)
    //

    if (steps.contains('loci')) {

        // loci come from the lrg blocks (hdll / lava) and from the pleio hits (conjfdr / pleio / mtag)
        if (!steps.contains('lrg') && !steps.contains('pleio')) {
            error("steps includes 'loci' but neither 'lrg' nor 'pleio': loci are built from the HDL-L / LAVA blocks and the conjFDR / PLEIO / MTAG results of the same run. Add lrg and/or pleio to steps.")
        }

        // one [ pair_id, meta1, qc1, meta2, qc2 ] per pair, used by both branches below
        def ch_pair_qc_loci = pairFiles(ch_pairs, SHERLOCK_QC.out.sumstats)
            .map { meta1, qc1, meta2, qc2 -> [ "${meta1.id}_${meta2.id}", meta1, qc1, meta2, qc2 ] }

        //
        // region loci: significant HDL-L / LAVA blocks -> shared SNPs inside them
        //

        if (steps.contains('lrg')) {

            // block edges are lrg_ref_build; they are lifted only if the QC files are in another build
            def ch_lrg_chain = channel.value([])
            if (params.lrg_ref_build != params.target_build) {

                def lrg_chain = params.chain_file
                if (params.lrg_chain_file != null) {
                    lrg_chain = params.lrg_chain_file
                }
                if (!lrg_chain) {
                    error("steps includes 'loci' and the HDL-L / LAVA blocks are ${params.lrg_ref_build} but target_build is ${params.target_build}: set lrg_chain_file (or chain_file) to a ${params.lrg_ref_build} -> ${params.target_build} chain in params.yaml.")
                }
                ch_lrg_chain = channel.value(file(lrg_chain, checkIfExists: true))
            }

            // one [ pair_id, method, results ] per region run
            def ch_region_hdll = ch_hdll.map { meta1, meta2, results ->
                [ "${meta1.id}_${meta2.id}", 'hdll', results ]
            }
            def ch_region_lava = ch_lava.map { meta1, meta2, bivar ->
                [ "${meta1.id}_${meta2.id}", 'lava', bivar ]
            }

            // + both traits' QC files
            def ch_region_in = ch_region_hdll.mix(ch_region_lava)
                .combine(ch_pair_qc_loci, by: 0)
                .map { pair_id, method, results, meta1, qc1, meta2, qc2 ->
                    def meta = [
                        id:           pair_id,
                        method:       method,
                        trait1:       meta1.id,
                        trait2:       meta2.id,
                        target_build: params.target_build,
                        ref_build:    params.lrg_ref_build
                    ]
                    [ meta, results, qc1, qc2 ]
                }

            // execute region loci
            SHERLOCK_REGIONLOCI(
                ch_region_in,
                ch_lrg_chain
            )
            ch_region_loci = SHERLOCK_REGIONLOCI.out.loci
        }

        //
        // SNP loci: conjFDR / PLEIO / MTAG hits -> PLINK clumps -> merged loci
        //

        if (steps.contains('pleio')) {

            // clumping needs an LD panel
            if (!params.ref_panel) {
                error("steps includes 'loci' but ref_panel is not set: add the PLINK LD panel prefix (e.g. /path/to/1000G.EUR.QC.ALL, without .bed/.bim/.fam) to params.yaml.")
            }

            // LD panel: PLINK prefix -> [ .bed, .bim, .fam ]
            def ch_ref_panel = channel.value([
                file("${params.ref_panel}.bed", checkIfExists: true),
                file("${params.ref_panel}.bim", checkIfExists: true),
                file("${params.ref_panel}.fam", checkIfExists: true)
            ])

            // lead SNP thresholds = the methods' own pass thresholds (script defaults if not set)
            def conjfdr_thresh = 0.05
            if (params.pleio_conjfdr_thresh != null) {
                conjfdr_thresh = params.pleio_conjfdr_thresh
            }
            def pleio_thresh = 5e-8
            if (params.pleio_pleio_thresh != null) {
                pleio_thresh = params.pleio_pleio_thresh
            }
            def mtag_thresh = 5e-8
            if (params.pleio_mtag_thresh != null) {
                mtag_thresh = params.pleio_mtag_thresh
            }

            // one [ meta, all.tsv ] per clump run (meta: pair id, method, column to clump on, threshold)
            def ch_clump_conjfdr = ch_conjfdr_all.map { meta1, meta2, all_tsv ->
                def meta = [ id: "${meta1.id}_${meta2.id}", method: 'conjfdr', p_field: 'conj_fdr', p_thresh: conjfdr_thresh ]
                [ meta, all_tsv ]
            }
            def ch_clump_pleio = ch_pleio_all.map { meta1, meta2, all_tsv ->
                def meta = [ id: "${meta1.id}_${meta2.id}", method: 'pleio', p_field: 'pleio_p', p_thresh: pleio_thresh ]
                [ meta, all_tsv ]
            }
            // MTAG: one run on the smaller p of the two traits (which trait drove it -> hit column)
            def ch_clump_mtag = ch_mtag_all.map { meta1, meta2, all_tsv ->
                def meta = [ id: "${meta1.id}_${meta2.id}", method: 'mtag', p_field: 'mtag_pval_min', p_thresh: mtag_thresh ]
                [ meta, all_tsv ]
            }

            def ch_clump_in = ch_clump_conjfdr.mix(ch_clump_pleio, ch_clump_mtag)

            // execute clumping
            SHERLOCK_CLUMP(
                ch_clump_in,
                ch_ref_panel
            )
            ch_clumps = SHERLOCK_CLUMP.out.clumps

            // clump meta already carries id + method; add the trait names and both QC files
            def ch_snp_in = ch_clumps
                .map { meta, clumps -> [ meta.id, meta, clumps ] }
                .combine(ch_pair_qc_loci, by: 0)
                .map { pair_id, meta, clumps, meta1, qc1, meta2, qc2 ->
                    def snp_meta = [
                        id:     pair_id,
                        method: meta.method,
                        trait1: meta1.id,
                        trait2: meta2.id
                    ]
                    [ snp_meta, clumps, qc1, qc2 ]
                }

            // execute SNP loci
            SHERLOCK_SNPLOCI(ch_snp_in)
            ch_snp_loci = SHERLOCK_SNPLOCI.out.loci
        }

        //
        // consensus loci: every method's loci for a pair -> loci, peaks and analysis windows
        //

        // one task per pair: groupTuple holds a pair back until every method's loci table is in
        def ch_consensus_in = ch_region_loci.mix(ch_snp_loci)
            .map { meta, loci -> [ meta.id, loci ] }
            .groupTuple()
            .combine(ch_pair_qc_loci, by: 0)
            .map { pair_id, method_loci, meta1, qc1, meta2, qc2 ->
                def consensus_meta = [
                    id:     pair_id,
                    trait1: meta1.id,
                    trait2: meta2.id
                ]
                [ consensus_meta, method_loci, qc1, qc2 ]
            }

        // execute consensus loci
        SHERLOCK_CONSENSUSLOCI(ch_consensus_in)
        ch_consensus_loci    = SHERLOCK_CONSENSUSLOCI.out.loci
        ch_consensus_windows = SHERLOCK_CONSENSUSLOCI.out.windows
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'sherlock_software_'  + 'versions.yml',
            sort: true,
            newLine: true
        )
    emit:
    qc             = SHERLOCK_QC.out.sumstats    // channel: [ meta, path(*.qc.tsv.gz) ]
    munged         = ch_munged                   // channel: [ meta, path(*.sumstats.gz) ]
    ldsc           = ch_ldsc                     // channel: [ meta1, meta2, path(*.ldsc.tsv) ]
    hdl            = ch_hdl                      // channel: [ meta1, meta2, path(*.hdl.tsv) ]
    hdll           = ch_hdll                     // channel: [ meta1, meta2, path(*.hdll.tsv) ]
    lava           = ch_lava                     // channel: [ meta1, meta2, path(*.lava_bivar.tsv) ]
    conjfdr        = ch_conjfdr                  // channel: [ meta1, meta2, path(*.conjfdr.pass.tsv) ]
    pleio          = ch_pleio                    // channel: [ meta1, meta2, path(*.pleio.pass.tsv) ]
    mtag           = ch_mtag                     // channel: [ meta1, meta2, path(*.mtag.pass.tsv) ]
    clumps         = ch_clumps                   // channel: [ meta, path(*.clumps) ]
    region_loci    = ch_region_loci              // channel: [ meta, path(*.loci.tsv) ]
    snp_loci       = ch_snp_loci                 // channel: [ meta, path(*.loci.tsv) ]
    consensus_loci    = ch_consensus_loci        // channel: [ meta, path(*.consensus.loci.tsv) ]
    consensus_windows = ch_consensus_windows     // channel: [ meta, path(*.consensus.windows.tsv) ]
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
