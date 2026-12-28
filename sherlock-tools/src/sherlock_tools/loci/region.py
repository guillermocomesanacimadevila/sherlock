import polars as pl 
from liftover import ChainFile


class RegionLoci:

    """ Function accumulator object for locus-extraction methods (LAVA / HDL-L) """

    def __init__(
            self,
            method: str,                 # "hdll" / "lava" -> goes into locus_id
            results: pl.DataFrame,
            qc1: pl.DataFrame,           # trait 1
            qc2: pl.DataFrame,           # trait 2
            p_col: str,
            rg_col: str,                 # HDL-L "rg" / LAVA "rho"
            n_col: str,                  # method's own SNP count: HDL-L "n_snps_ref" / LAVA "n_snps"
            start_col: str,
            stop_col: str,
            target_build: str,
            ref_build: str = "GRCh37",
            chain_file: str | None = None,
            p_thresh: float = 0.05,
            min_coverage: float = 0.5
    ):

        self.method  = method
        self.results = results
        self.qc1     = qc1
        self.qc2     = qc2

        # cols
        self.p_col     = p_col
        self.rg_col    = rg_col
        self.n_col     = n_col
        self.start_col = start_col
        self.stop_col  = stop_col

        # thresholds
        self.p_thresh     = p_thresh
        self.min_coverage = min_coverage

        # builds
        self.ref_build    = ref_build  # build of the block coordinates (shipped refs = GRCh37)
        self.target_build = target_build
        self.chain_file   = chain_file  # ref_build -> target_build, only needed if they differ

        # loci out dfs
        self.locus1 = None
        self.locus2 = None
        self.shared = None

    def _keep_significant(self):
        """ retain rg-significant LD blocks """
        df = self.results.filter(
            pl.col(self.p_col) < self.p_thresh
        )
        print(f"Removed non-significant blocks: {self.results.height - df.height}")
        print(f"Rows after significance filter: {df.height}")
        self.results = df
        return df

    def _lift_point(self, converter, chrom, pos, direction, step=1000, max_shift=100_000):
        """ lift one block edge; if it fails, move 1 kb inwards and try again (up to 100 kb) """

        chrom = str(chrom)
        shift = 0

        while shift <= max_shift:
            pos_try = pos + direction * shift
            hits    = converter[f"chr{chrom}"][pos_try]

            # good hit = lands on the same chromosome (not another chr / alt contig)
            if len(hits) > 0 and hits[0][0].replace("chr", "") == chrom:
                return hits[0][1]

            shift += step

        return None

    def _lift_blocks(self):
        """ method block edges (ref_build) -> block_start / block_stop (target_build) """

        # keep the method's own edges as ref_start / ref_stop
        df = self.results.rename({
            self.start_col: "ref_start",
            self.stop_col: "ref_stop"
        })
        df = df.with_columns(pl.lit(self.ref_build).alias("ref_build"))

        # same build -> just copy the edges
        if self.ref_build == self.target_build:
            df = df.with_columns(
                pl.col("ref_start").cast(pl.Int64).alias("block_start"),
                pl.col("ref_stop").cast(pl.Int64).alias("block_stop")
            )
            print(f"Skipping block liftover: already {self.target_build}")
            self.results = df
            return df

        # different build -> chain file needed
        if self.chain_file is None:
            raise ValueError(
                f"Blocks are {self.ref_build} but target is {self.target_build}: "
                f"a chain file ({self.ref_build} -> {self.target_build}) is needed"
            )

        converter = ChainFile(self.chain_file, one_based=True)

        chrs   = df["chr"].to_list()
        starts = df["ref_start"].to_list()
        stops  = df["ref_stop"].to_list()

        new_starts = []
        new_stops  = []

        for chrom, start, stop in zip(chrs, starts, stops):
            new_start = self._lift_point(converter, chrom, start, direction=1)    # start moves right
            new_stop  = self._lift_point(converter, chrom, stop, direction=-1)    # stop moves left

            # flipped or empty after lifting -> can't use it
            if new_start is not None and new_stop is not None and new_start >= new_stop:
                new_start = None
                new_stop  = None

            new_starts.append(new_start)
            new_stops.append(new_stop)

        df = df.with_columns(
            pl.Series("block_start", new_starts, dtype=pl.Int64),
            pl.Series("block_stop", new_stops, dtype=pl.Int64)
        )

        n_before = df.height
        df = df.drop_nulls(["block_start", "block_stop"])
        print(f"Removed blocks that failed liftover: {n_before - df.height}")
        print(f"Blocks after liftover: {df.height}")

        self.results = df
        return df

    def _map_to_sumstats(self):
        """ significant blocks -> SNPs shared by both traits inside them (full sumstats, target build) """

        # lifted block edges (target build), same CHR type as QC
        blocks = self.results.select(
            pl.col("block_id").cast(pl.String),
            pl.col("chr").cast(pl.Int64).alias("CHR"),
            pl.col("block_start").cast(pl.Int64),
            pl.col("block_stop").cast(pl.Int64)
        )

        # SNPs present in both traits
        snps1 = self.qc1.select("SNP", "CHR", "BP")
        snps2 = self.qc2.select("SNP")
        both  = snps1.join(snps2, on="SNP", how="inner")
        both  = both.with_columns(pl.col("CHR").cast(pl.Int64))
        print(f"SNPs shared by both traits: {both.height}")

        # shared SNPs inside each block
        in_blocks = both.join(blocks, on="CHR")
        in_blocks = in_blocks.filter(
            pl.col("BP") >= pl.col("block_start"),
            pl.col("BP") <= pl.col("block_stop")
        )
        in_blocks = in_blocks.select("SNP", "block_id")
        print(f"Shared SNPs in blocks: {in_blocks.height}")

        # full sumstats for those SNPs, per trait (same SNPs in both)
        locus1 = self.qc1.join(in_blocks, on="SNP", how="inner")
        locus2 = self.qc2.join(in_blocks, on="SNP", how="inner")

        # both traits side by side
        keys   = ["SNP", "CHR", "BP", "block_id"]
        stats1 = [col for col in locus1.columns if col not in keys]
        stats2 = [col for col in locus2.columns if col not in keys]

        trait1 = locus1.rename({col: col + "_1" for col in stats1})
        trait2 = locus2.rename({col: col + "_2" for col in stats2})
        trait2 = trait2.drop("CHR", "BP") # positions taken from trait 1
        shared = trait1.join(trait2, on=["SNP", "block_id"], how="inner")

        # per-block edges 
        edges = shared.group_by("block_id").agg(
            pl.col("BP").min().alias("start"),
            pl.col("BP").max().alias("end"),
            pl.len().alias("n_shared")
        )

        # add to the blocks (left join keeps blocks with no SNPs)
        df = self.results.with_columns(pl.col("block_id").cast(pl.String))
        df = df.join(edges, on="block_id", how="left")

        print(f"Blocks with no shared SNPs: {df.filter(pl.col('n_shared').is_null()).height}")
        print(f"Blocks mapped to QC: {df.height}")

        self.locus1  = locus1
        self.locus2  = locus2
        self.shared  = shared
        self.results = df
        return df

    def _align_shared(self):
        """ align trait 2 to trait 1's alleles in shared (flip BETA_2 / FRQ_2 when swapped) """
        df = self.shared

        # allele order of trait 2 vs trait 1
        same    = (pl.col("A1_2") == pl.col("A1_1")) & (pl.col("A2_2") == pl.col("A2_1"))
        swapped = (pl.col("A1_2") == pl.col("A2_1")) & (pl.col("A2_2") == pl.col("A1_1"))

        # drop alleles who's alelles don't match in either order 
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

        # redo block edges + counts (dropped SNPs can change them)
        edges = df.group_by("block_id").agg(
            pl.col("BP").min().alias("start"),
            pl.col("BP").max().alias("end"),
            pl.len().alias("n_shared")
        )
        results = self.results.drop("start", "end", "n_shared")
        results = results.join(edges, on="block_id", how="left")

        self.shared  = df
        self.results = results
        return df

    def _flag_blocks(self):
        """ flag blocks where we found few shared SNPs vs the method's own count (nothing dropped) """

        df = self.results.with_columns(
            (pl.col("n_shared") / pl.col(self.n_col)).alias("coverage")
        )
        df = df.with_columns(
            (pl.col("coverage") < self.min_coverage).fill_null(True).alias("low_coverage")
        )

        print(f"Blocks flagged low coverage (< {self.min_coverage}): {df.filter(pl.col('low_coverage')).height}")
        self.results = df
        return df

    def _pick_leads(self):
        """ per block: lead SNP trait 1, trait 2, and shared lead (lowest max(P_1, P_2)) """

        max_p = pl.max_horizontal("P_1", "P_2")

        leads = self.shared.group_by("block_id").agg(
            pl.col("SNP").sort_by("P_1").first().alias("lead_snp_1"),
            pl.col("P_1").min().alias("lead_p_1"),
            pl.col("SNP").sort_by("P_2").first().alias("lead_snp_2"),
            pl.col("P_2").min().alias("lead_p_2"),
            pl.col("SNP").sort_by(max_p).first().alias("lead_snp_shared"),
            max_p.min().alias("lead_p_shared")
        )

        df = self.results.join(leads, on="block_id", how="left")
        self.results = df
        return df

    def _set_direction(self):
        """ sign of local rg -> concordant / discordant """

        df = self.results.with_columns(
            pl.when(pl.col(self.rg_col) > 0).then(pl.lit("concordant"))
            .when(pl.col(self.rg_col) < 0).then(pl.lit("discordant"))
            .otherwise(None)
            .alias("direction")
        )

        print(f"Concordant blocks: {df.filter(pl.col('direction') == 'concordant').height}")
        print(f"Discordant blocks: {df.filter(pl.col('direction') == 'discordant').height}")
        self.results = df
        return df

    def _standardise_shape(self):
        """ same columns for HDL-L and LAVA + locus_id """

        # blocks with no shared SNPs have no locus coords -> can't go downstream
        n_before = self.results.height
        df = self.results.drop_nulls(["start", "end"])
        print(f"Removed blocks with no shared SNPs: {n_before - df.height}")

        df = df.with_columns(
            (pl.lit(f"{self.method}:") + pl.col("block_id")).alias("locus_id"),
            pl.lit(self.method).alias("method"),
            pl.col("chr").cast(pl.Int64).alias("CHR"),
            pl.col(self.rg_col).alias("rg"),
            pl.col(self.p_col).alias("p")
        )

        df = df.select(
            "locus_id", "method", "block_id",
            "CHR", "start", "end", "n_shared",
            "ref_build", "ref_start", "ref_stop",
            "rg", "p", "direction",
            "lead_snp_1", "lead_p_1",
            "lead_snp_2", "lead_p_2",
            "lead_snp_shared", "lead_p_shared",
            "coverage", "low_coverage"
        )
        df = df.sort("CHR", "start")

        # SNP files in genomic order too
        self.locus1 = self.locus1.sort("CHR", "BP")
        self.locus2 = self.locus2.sort("CHR", "BP")
        self.shared = self.shared.sort("CHR", "BP")

        print(f"Loci: {df.height}")
        self.results = df
        return df

    def run(self):
        self._keep_significant()
        self._lift_blocks()
        self._map_to_sumstats()
        self._align_shared()
        self._flag_blocks()
        self._pick_leads()
        self._set_direction()
        self._standardise_shape()
        return self.results
