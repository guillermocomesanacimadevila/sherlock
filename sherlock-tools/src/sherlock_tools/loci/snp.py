import polars as pl


class SnpLoci:

    """
    Object to map loci/hits from SNP-based methods (after PLINK clumping)
    - conjFDR  (conj_fdr  < 0.05)
    - PLEIO    (pleio_p   < 5e-8)
    - MTAG     (mtag_pval < 5e-8, per trait)

    - before this object (PLINK2 --clump, own module)
    -> method .all.tsv -> clump on the method's significance col
       (--clump-p1 thresh, --clump-r2 0.6, --clump-kb 250, 1000G panel)
    -> PLINK picks lead = lowest p, groups SNPs in LD (r2 >= 0.6, 250 kb) into its clump

    - steps
    -> _read_clumps       one row per lead SNP + its clump members (rsIDs, from SP2)
    -> _clump_edges       members -> qc1/qc2 positions (target build) -> start/stop per clump
    -> _merge_clumps      clumps overlapping or < 250 kb apart -> one locus
                          -> block_id, chr, block_start, block_stop
    -> _map_to_sumstats   shared SNPs of both traits inside each locus (full sumstats)
    -> _align_shared      trait 2 aligned to trait 1's alleles
    -> _pick_leads        lead SNP trait 1 / trait 2 / shared
    -> _set_direction     sign of BETA_1 x BETA_2 at the shared lead
    -> _standardise_shape same columns as RegionLoci + locus_id
    """


    def __init__(
            self,
            method: str,                 # "conjfdr" / "pleio" / "mtag" -> goes into locus_id
            clumps: pl.DataFrame,        # PLINK2 .clumps (one row per lead SNP)
            qc1: pl.DataFrame,           # trait 1
            qc2: pl.DataFrame,           # trait 2
            merge_kb: int = 250          # clumps closer than this -> one locus
    ):

        self.method = method
        self.clumps = clumps
        self.qc1    = qc1
        self.qc2    = qc2

        # merging
        self.merge_kb = merge_kb

        # loci out dfs
        self.locus1 = None
        self.locus2 = None
        self.shared = None

    def _read_clumps(self):
        """ PLINK .clumps -> one row per SNP: clump_id, lead_snp, lead_p, SNP """

        # keep lead, its p and its members; number clumps in file order (1 = strongest)
        df = (
            self.clumps
            .select("ID", "P", "SP2")
            .rename({"ID": "lead_snp", "P": "lead_p"})
            .with_row_index("clump_id", offset=1)
        )

        # members "rs1,rs2,rs3" -> list; "." (no members) -> empty list
        df = df.with_columns(
            pl.when(pl.col("SP2") == ".")
            .then(pl.lit([], dtype=pl.List(pl.String)))
            .otherwise(pl.col("SP2").str.split(","))
            .alias("members")
        )

        # lead + members -> one row per SNP
        df = (
            df
            .with_columns(pl.concat_list("lead_snp", "members").alias("SNP"))
            .drop("SP2", "members")
            .explode("SNP")
        )

        print(f"Clumps: {self.clumps.height}")
        print(f"SNPs in clumps: {df.height}")
        self.clumps = df
        return df

    def _clump_edges(self):
        """ clump members -> trait 1 QC positions (target build) -> start / stop per clump """

        # positions from QC (target build), not from .clumps (panel build)
        pos = self.qc1.select(
            "SNP",
            pl.col("CHR").cast(pl.Int64),
            pl.col("BP").cast(pl.Int64)
        )
        df = self.clumps.join(pos, on="SNP", how="inner")
        print(f"Clump SNPs not in trait 1 QC: {self.clumps.height - df.height}")

        # one row per clump: its chromosome and the outermost member positions
        edges = df.group_by("clump_id", "lead_snp", "lead_p").agg(
            pl.col("CHR").first(),
            pl.col("BP").min().alias("clump_start"),
            pl.col("BP").max().alias("clump_stop"),
            pl.len().alias("n_clump_snps")
        )
        edges = edges.sort("CHR", "clump_start")

        print(f"Clumps with positions: {edges.height}")
        self.clumps = edges
        return edges

    def _merge_clumps(self):
        """ clumps overlapping or < merge_kb apart -> one locus (block_id) """

        gap = self.merge_kb * 1000
        df  = self.clumps.sort("CHR", "clump_start")

        # furthest stop reached by the clumps before this one, within the chromosome
        df = df.with_columns(
            pl.col("clump_stop").cum_max().shift(1).over("CHR").alias("prev_stop")
        )

        # new locus = first clump of a chromosome, or a gap bigger than merge_kb
        df = df.with_columns(
            (pl.col("prev_stop").is_null() | (pl.col("clump_start") > pl.col("prev_stop") + gap))
            .alias("new_block")
        )

        # number the loci 1..N down the sorted frame
        df = df.with_columns(
            pl.col("new_block").cum_sum().cast(pl.String).alias("block_id")
        )

        # one row per locus
        blocks = df.group_by("block_id").agg(
            pl.col("CHR").first(),
            pl.col("clump_start").min().alias("block_start"),
            pl.col("clump_stop").max().alias("block_stop"),
            pl.len().alias("n_clumps"),
            pl.col("n_clump_snps").sum(),
            pl.col("lead_snp").sort_by("lead_p").first().alias("method_lead_snp"),
            pl.col("lead_p").min().alias("method_lead_p")
        )
        blocks = blocks.sort("CHR", "block_start")

        print(f"Clumps merged: {df.height} -> {blocks.height} loci")
        self.clumps = blocks
        return blocks

    def _map_to_sumstats(self):
        """ loci -> SNPs shared by both traits inside them (full sumstats, target build) """

        # locus edges, same CHR type as QC
        blocks = self.clumps.select(
            pl.col("block_id").cast(pl.String),
            pl.col("CHR").cast(pl.Int64),
            pl.col("block_start").cast(pl.Int64),
            pl.col("block_stop").cast(pl.Int64)
        )

        # SNPs present in both traits
        snps1 = self.qc1.select("SNP", "CHR", "BP")
        snps2 = self.qc2.select("SNP")
        both  = snps1.join(snps2, on="SNP", how="inner")
        both  = both.with_columns(pl.col("CHR").cast(pl.Int64))
        print(f"SNPs shared by both traits: {both.height}")

        # shared SNPs inside each locus
        in_blocks = both.join(blocks, on="CHR")
        in_blocks = in_blocks.filter(
            pl.col("BP") >= pl.col("block_start"),
            pl.col("BP") <= pl.col("block_stop")
        )
        in_blocks = in_blocks.select("SNP", "block_id")
        print(f"Shared SNPs in loci: {in_blocks.height}")

        # full sumstats for those SNPs, per trait (same SNPs in both)
        locus1 = self.qc1.join(in_blocks, on="SNP", how="inner")
        locus2 = self.qc2.join(in_blocks, on="SNP", how="inner")

        # both traits side by side
        keys   = ["SNP", "CHR", "BP", "block_id"]
        stats1 = [col for col in locus1.columns if col not in keys]
        stats2 = [col for col in locus2.columns if col not in keys]

        trait1 = locus1.rename({col: col + "_1" for col in stats1})
        trait2 = locus2.rename({col: col + "_2" for col in stats2})
        trait2 = trait2.drop("CHR", "BP")  # positions taken from trait 1
        shared = trait1.join(trait2, on=["SNP", "block_id"], how="inner")

        # per-locus edges
        edges = shared.group_by("block_id").agg(
            pl.col("BP").min().alias("start"),
            pl.col("BP").max().alias("end"),
            pl.len().alias("n_shared")
        )

        # add to the loci (left join keeps loci with no SNPs)
        df = self.clumps.with_columns(pl.col("block_id").cast(pl.String))
        df = df.join(edges, on="block_id", how="left")

        print(f"Loci with no shared SNPs: {df.filter(pl.col('n_shared').is_null()).height}")
        print(f"Loci mapped to QC: {df.height}")

        self.locus1 = locus1
        self.locus2 = locus2
        self.shared = shared
        self.clumps = df
        return df

    def _align_shared(self):
        """ align trait 2 to trait 1's alleles in shared (flip BETA_2 / FRQ_2 when swapped) """
        df = self.shared

        # allele order of trait 2 vs trait 1
        same    = (pl.col("A1_2") == pl.col("A1_1")) & (pl.col("A2_2") == pl.col("A2_1"))
        swapped = (pl.col("A1_2") == pl.col("A2_1")) & (pl.col("A2_2") == pl.col("A1_1"))

        # drop SNPs whose alleles don't match in either order
        n_before = df.height
        df = df.filter(same | swapped)
        print(f"Removed allele mismatches: {n_before - df.height}")
        print(f"Swapped SNPs flipped: {df.filter(swapped).height}")

        # flip trait 2 where swapped
        df = df.with_columns(
            pl.when(swapped).then(-pl.col("BETA_2")).otherwise(pl.col("BETA_2")).alias("BETA_2")
        )
        if "FRQ_2" in df.columns:
            df = df.with_columns(
                pl.when(swapped).then(1 - pl.col("FRQ_2")).otherwise(pl.col("FRQ_2")).alias("FRQ_2")
            )

        # only 1 allele set
        df = df.drop("A1_2", "A2_2")
        df = df.rename({"A1_1": "A1", "A2_1": "A2"})

        # keep locus1 / locus2 on the same SNPs (semi = keep rows that are in kept, add no columns)
        kept        = df.select("SNP", "block_id")
        self.locus1 = self.locus1.join(kept, on=["SNP", "block_id"], how="semi")
        self.locus2 = self.locus2.join(kept, on=["SNP", "block_id"], how="semi")

        # redo locus edges + counts (dropped SNPs can change them)
        edges = df.group_by("block_id").agg(
            pl.col("BP").min().alias("start"),
            pl.col("BP").max().alias("end"),
            pl.len().alias("n_shared")
        )
        clumps = self.clumps.drop("start", "end", "n_shared")
        clumps = clumps.join(edges, on="block_id", how="left")

        self.shared = df
        self.clumps = clumps
        return df

    def _pick_leads(self):
        """ per locus: lead SNP trait 1, trait 2, and shared lead (lowest max(P_1, P_2)) """

        max_p = pl.max_horizontal("P_1", "P_2")

        leads = self.shared.group_by("block_id").agg(
            pl.col("SNP").sort_by("P_1").first().alias("lead_snp_1"),
            pl.col("P_1").min().alias("lead_p_1"),
            pl.col("SNP").sort_by("P_2").first().alias("lead_snp_2"),
            pl.col("P_2").min().alias("lead_p_2"),
            pl.col("SNP").sort_by(max_p).first().alias("lead_snp_shared"),
            max_p.min().alias("lead_p_shared")
        )

        df = self.clumps.join(leads, on="block_id", how="left")
        self.clumps = df
        return df

    def _set_direction(self):
        """ GWAS beta == concordant / discordant """

        # betas of the shared lead SNP of each locus (trait 2 already aligned)
        betas = self.shared.select(
            "block_id",
            pl.col("SNP").alias("lead_snp_shared"),
            "BETA_1", "BETA_2"
        )
        df = self.clumps.join(betas, on=["block_id", "lead_snp_shared"], how="left")

        df = df.with_columns(
            (pl.col("BETA_1") * pl.col("BETA_2")).alias("beta_product")
        )
        df = df.with_columns(
            pl.when(pl.col("beta_product") > 0).then(pl.lit("concordant"))
            .when(pl.col("beta_product") < 0).then(pl.lit("discordant"))
            .otherwise(None)
            .alias("direction")
        )
        df = df.drop("BETA_1", "BETA_2", "beta_product")

        print(f"Concordant loci: {df.filter(pl.col('direction') == 'concordant').height}")
        print(f"Discordant loci: {df.filter(pl.col('direction') == 'discordant').height}")
        self.clumps = df
        return df

    def _standardise_shape(self):
        """ same shape as RegionLoci + locus_id """

        # loci with no shared SNPs have no coords -> can't go downstream
        n_before = self.clumps.height
        df = self.clumps.drop_nulls(["start", "end"])
        print(f"Removed loci with no shared SNPs: {n_before - df.height}")

        df = df.with_columns(
            (pl.lit(f"{self.method}:") + pl.col("block_id")).alias("locus_id"),
            pl.lit(self.method).alias("method"),
            pl.col("CHR").cast(pl.Int64)
        )

        df = df.select(
            "locus_id", "method", "block_id",
            "CHR", "start", "end", "n_shared",
            "block_start", "block_stop", "n_clumps", "n_clump_snps",
            "method_lead_snp", "method_lead_p", "direction",
            "lead_snp_1", "lead_p_1",
            "lead_snp_2", "lead_p_2",
            "lead_snp_shared", "lead_p_shared"
        )
        df = df.sort("CHR", "start")

        # SNP files in genomic order too
        self.locus1 = self.locus1.sort("CHR", "BP")
        self.locus2 = self.locus2.sort("CHR", "BP")
        self.shared = self.shared.sort("CHR", "BP")

        print(f"Loci: {df.height}")
        self.clumps = df
        return df

    def run(self):
        self._read_clumps()
        self._clump_edges()
        self._merge_clumps()
        self._map_to_sumstats()
        self._align_shared()
        self._pick_leads()
        self._set_direction()
        self._standardise_shape()
        return self.clumps
