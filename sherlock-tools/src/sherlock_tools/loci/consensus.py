import polars as pl


class ConsensusLoci:

    """
    Object to merge the per-method loci of one trait pair into consensus loci
    - region methods: hdll, lava            (RegionLoci output, LD blocks)
    - SNP methods:    conjfdr, pleio, mtag  (SnpLoci output, clumps)

    - structure: locus -> peak -> window
      locus   = everything that overlaps, across all methods (the reporting unit)
      peak    = one signal inside it, from the SNP methods (a locus can hold several)
      window  = one candidate interval to run downstream on:
                the whole locus, each peak merged, and each method's own edges
                (identical intervals are deduped, the methods are credited to the survivor)

    - steps
    -> _read_loci         all methods stacked, one row per method locus
    -> _merge_loci        overlapping method loci -> one locus (locus_id)
    -> _find_peaks        SNP-method loci merged among themselves inside a locus (peak)
    -> _make_windows      candidate intervals, deduped, tagged, named (window_id, folder)
    -> _map_to_sumstats   shared SNPs of both traits inside each window (full sumstats)
    -> _align_shared      trait 2 aligned to trait 1's alleles
    -> _pick_leads        lead SNP trait 1 / trait 2 / shared, per window
    -> _set_direction     sign of BETA_1 x BETA_2 at the shared lead
    -> _standardise_shape final loci + windows tables
    """


    def __init__(
            self,
            loci: dict[str, pl.DataFrame],              # method -> its .loci.tsv
            qc1: pl.DataFrame,                          # trait 1
            qc2: pl.DataFrame,                          # trait 2
            merge_kb: int = 0,                          # intervals closer than this -> merged (0 = overlap only)
            snp_methods: tuple = ("conjfdr", "pleio", "mtag")   # the methods that can narrow a locus
    ):

        self.loci_in = loci
        self.qc1     = qc1
        self.qc2     = qc2

        # merging
        self.merge_kb    = merge_kb
        self.snp_methods = snp_methods
        self.methods     = sorted(loci.keys())

        # out dfs
        self.members = None   # one row per method locus, with its locus_id + peak
        self.loci    = None   # one row per locus
        self.windows = None   # one row per window (what downstream runs on)
        self.locus1  = None
        self.locus2  = None
        self.shared  = None

    def _read_loci(self):
        """ per-method loci tables -> one frame, one row per method locus """

        frames = []

        for method in self.methods:
            df = self.loci_in[method]

            # only the columns RegionLoci and SnpLoci both write
            df = df.select(
                pl.col("locus_id").cast(pl.String).alias("method_locus_id"),
                pl.lit(method).alias("method"),
                pl.col("CHR").cast(pl.Int64),
                pl.col("start").cast(pl.Int64),
                pl.col("end").cast(pl.Int64),
                pl.col("direction").cast(pl.String).alias("method_direction")
            )

            # region methods see blocks, SNP methods see clumps -> only SNP methods can narrow
            df = df.with_columns(pl.lit(method in self.snp_methods).alias("is_snp"))

            print(f"Loci from {method}: {df.height}")
            frames.append(df)

        df = pl.concat(frames)
        df = df.sort("CHR", "start")

        print(f"Method loci in: {df.height}")
        self.members = df
        return df

    def _merge_loci(self):
        """ method loci overlapping or < merge_kb apart -> one locus """

        gap = self.merge_kb * 1000
        df  = self.members.sort("CHR", "start")

        # furthest end reached by the loci before this one, within the chromosome
        df = df.with_columns(
            pl.col("end").cum_max().shift(1).over("CHR").alias("prev_end")
        )

        # new locus = first locus of a chromosome, or a gap bigger than merge_kb
        df = df.with_columns(
            (pl.col("prev_end").is_null() | (pl.col("start") > pl.col("prev_end") + gap))
            .alias("new_locus")
        )

        # number the loci 1..N down the sorted frame
        df = df.with_columns(
            pl.col("new_locus").cum_sum().cast(pl.Int64).alias("locus_n")
        )
        df = df.drop("prev_end", "new_locus")

        # one row per locus
        loci = df.group_by("locus_n").agg(
            pl.col("CHR").first(),
            pl.col("start").min().alias("locus_start"),
            pl.col("end").max().alias("locus_end"),
            pl.len().alias("n_input_loci"),
            pl.col("method").unique().sort().alias("methods")
        )
        loci = loci.sort("CHR", "locus_start")

        # the locus name, also the top folder downstream
        loci = loci.with_columns(
            (pl.lit("chr") + pl.col("CHR").cast(pl.String)
             + pl.lit("_") + pl.col("locus_start").cast(pl.String)
             + pl.lit("_") + pl.col("locus_end").cast(pl.String)).alias("locus_id")
        )

        df = df.join(loci.select("locus_n", "locus_id"), on="locus_n", how="left")

        print(f"Method loci merged: {df.height} -> {loci.height} loci")
        self.members = df
        self.loci    = loci
        return loci

    def _find_peaks(self):
        """ SNP-method loci merged among themselves inside a locus -> peaks (1..k, left to right) """

        gap = self.merge_kb * 1000
        snp = self.members.filter(pl.col("is_snp")).sort("CHR", "start")

        # no SNP method in this pair -> no peaks anywhere
        if snp.height == 0:
            print("No SNP-method loci: every locus stays whole")
            self.members = self.members.with_columns(pl.lit(None, dtype=pl.Int64).alias("peak"))
            return self.members

        # same merge as above, but restarting inside each locus
        snp = snp.with_columns(
            pl.col("end").cum_max().shift(1).over("locus_n").alias("prev_end")
        )
        snp = snp.with_columns(
            (pl.col("prev_end").is_null() | (pl.col("start") > pl.col("prev_end") + gap))
            .alias("new_peak")
        )
        snp = snp.with_columns(
            pl.col("new_peak").cum_sum().over("locus_n").cast(pl.Int64).alias("peak")
        )

        # region-method rows keep peak = null (they define no peak)
        peaks = snp.select("method_locus_id", "peak")
        df    = self.members.join(peaks, on="method_locus_id", how="left")

        n_peaks = snp.select("locus_n", "peak").unique().height
        print(f"Peaks found: {n_peaks} in {snp['locus_n'].n_unique()} loci")

        self.members = df
        return df

    def _make_windows(self):
        """ candidate intervals per locus: the locus, each peak merged, each method's own edges """

        # 1. the whole locus
        locus_w = self.loci.select(
            "locus_id",
            pl.col("CHR").cast(pl.Int64),
            pl.lit(0).cast(pl.Int64).alias("peak"),
            pl.col("locus_start").cast(pl.Int64).alias("start"),
            pl.col("locus_end").cast(pl.Int64).alias("end"),
            pl.col("methods"),
            pl.lit("locus").alias("source")
        )

        snp = self.members.filter(pl.col("is_snp"))

        # 2. each peak, all its methods merged
        peak_w = snp.group_by("locus_id", "CHR", "peak").agg(
            pl.col("start").min(),
            pl.col("end").max(),
            pl.col("method").unique().sort().alias("methods")
        )
        peak_w = peak_w.select(
            "locus_id",
            pl.col("CHR").cast(pl.Int64),
            pl.col("peak").cast(pl.Int64),
            pl.col("start").cast(pl.Int64),
            pl.col("end").cast(pl.Int64),
            pl.col("methods"),
            pl.lit("merged").alias("source")
        )

        # 3. each method's own edges inside a peak
        meth_w = snp.group_by("locus_id", "CHR", "peak", "method").agg(
            pl.col("start").min(),
            pl.col("end").max()
        )
        meth_w = meth_w.select(
            "locus_id",
            pl.col("CHR").cast(pl.Int64),
            pl.col("peak").cast(pl.Int64),
            pl.col("start").cast(pl.Int64),
            pl.col("end").cast(pl.Int64),
            pl.concat_list("method").alias("methods"),
            pl.lit("method").alias("source")
        )

        df = pl.concat([locus_w, peak_w, meth_w])
        print(f"Candidate windows: {df.height}")

        # identical edges -> one window; locus beats merged beats method
        rank = (
            pl.when(pl.col("source") == "locus").then(0)
            .when(pl.col("source") == "merged").then(1)
            .otherwise(2)
        )
        df = df.with_columns(rank.alias("rank")).sort("rank", "peak")

        df = df.group_by("locus_id", "CHR", "start", "end", maintain_order=True).agg(
            pl.col("peak").first(),
            pl.col("source").first(),
            pl.col("methods").list.explode().unique().sort().alias("methods")
        )
        print(f"Windows after dedupe: {df.height}")

        # tag = what the folder is called after the peak number, and it follows where the
        # window came from, not how many methods back it: two methods can share edges inside
        # a peak without being that peak's merged window (they would collide with it)
        df = df.with_columns(
            pl.when(pl.col("source") == "locus").then(pl.lit("locus"))
            .when((pl.col("source") == "merged") & (pl.col("methods").list.len() > 1))
            .then(pl.lit("merged"))
            .otherwise(pl.col("methods").list.join("_"))
            .alias("tag")
        )

        df = df.with_columns(
            pl.when(pl.col("peak") == 0).then(pl.lit("locus"))
            .otherwise(pl.lit("peak") + pl.col("peak").cast(pl.String) + pl.lit("_") + pl.col("tag"))
            .alias("folder"),
            (pl.lit("chr") + pl.col("CHR").cast(pl.String)
             + pl.lit("_") + pl.col("start").cast(pl.String)
             + pl.lit("_") + pl.col("end").cast(pl.String)).alias("window_id"),
            pl.col("methods").list.len().cast(pl.Int64).alias("n_methods"),
            ((pl.col("end") - pl.col("start")) / 1000).round(1).alias("kb")
        )
        df = df.with_columns(pl.col("methods").list.join(",").alias("methods"))
        df = df.sort("CHR", "start", "peak")

        self.windows = df
        return df

    def _map_to_sumstats(self):
        """ windows -> SNPs shared by both traits inside them (full sumstats, target build) """

        # window edges, same CHR type as QC
        blocks = self.windows.select(
            pl.col("window_id").cast(pl.String),
            pl.col("CHR").cast(pl.Int64),
            pl.col("start").cast(pl.Int64).alias("window_start"),
            pl.col("end").cast(pl.Int64).alias("window_stop")
        )

        # SNPs present in both traits
        snps1 = self.qc1.select("SNP", "CHR", "BP")
        snps2 = self.qc2.select("SNP")
        both  = snps1.join(snps2, on="SNP", how="inner")
        both  = both.with_columns(pl.col("CHR").cast(pl.Int64))
        print(f"SNPs shared by both traits: {both.height}")

        # shared SNPs inside each window (windows overlap, so a SNP can land in several)
        # one chromosome at a time: whole-genome, every SNP against every window at once
        # builds a huge frame before the filter throws most of it away
        hits = []

        for chrom in blocks["CHR"].unique().sort().to_list():
            snps_chr  = both.filter(pl.col("CHR") == chrom)
            block_chr = blocks.filter(pl.col("CHR") == chrom)

            hit = snps_chr.join(block_chr, on="CHR")
            hit = hit.filter(
                pl.col("BP") >= pl.col("window_start"),
                pl.col("BP") <= pl.col("window_stop")
            )
            hits.append(hit.select("SNP", "window_id"))

        if hits:
            in_blocks = pl.concat(hits)
        else:
            in_blocks = pl.DataFrame(schema={"SNP": pl.String, "window_id": pl.String})

        print(f"Shared SNPs in windows: {in_blocks.height}")

        # full sumstats for those SNPs, per trait (same SNPs in both)
        locus1 = self.qc1.join(in_blocks, on="SNP", how="inner")
        locus2 = self.qc2.join(in_blocks, on="SNP", how="inner")

        # both traits side by side
        keys   = ["SNP", "CHR", "BP", "window_id"]
        stats1 = [col for col in locus1.columns if col not in keys]
        stats2 = [col for col in locus2.columns if col not in keys]

        trait1 = locus1.rename({col: col + "_1" for col in stats1})
        trait2 = locus2.rename({col: col + "_2" for col in stats2})
        trait2 = trait2.drop("CHR", "BP")  # positions taken from trait 1
        shared = trait1.join(trait2, on=["SNP", "window_id"], how="inner")

        # SNP count per window
        counts = shared.group_by("window_id").agg(pl.len().alias("n_shared"))
        df     = self.windows.join(counts, on="window_id", how="left")

        print(f"Windows with no shared SNPs: {df.filter(pl.col('n_shared').is_null()).height}")

        self.locus1  = locus1
        self.locus2  = locus2
        self.shared  = shared
        self.windows = df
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
        kept        = df.select("SNP", "window_id")
        self.locus1 = self.locus1.join(kept, on=["SNP", "window_id"], how="semi")
        self.locus2 = self.locus2.join(kept, on=["SNP", "window_id"], how="semi")

        # redo the counts (dropped SNPs can change them)
        counts  = df.group_by("window_id").agg(pl.len().alias("n_shared"))
        windows = self.windows.drop("n_shared")
        windows = windows.join(counts, on="window_id", how="left")

        self.shared  = df
        self.windows = windows
        return df

    def _pick_leads(self):
        """ per window: lead SNP trait 1, trait 2, and shared lead (lowest max(P_1, P_2)) """

        max_p = pl.max_horizontal("P_1", "P_2")

        leads = self.shared.group_by("window_id").agg(
            pl.col("SNP").sort_by("P_1").first().alias("lead_snp_1"),
            pl.col("P_1").min().alias("lead_p_1"),
            pl.col("SNP").sort_by("P_2").first().alias("lead_snp_2"),
            pl.col("P_2").min().alias("lead_p_2"),
            pl.col("SNP").sort_by(max_p).first().alias("lead_snp_shared"),
            max_p.min().alias("lead_p_shared")
        )

        df = self.windows.join(leads, on="window_id", how="left")
        self.windows = df
        return df

    def _set_direction(self):
        """ GWAS beta == concordant / discordant """

        # betas of the shared lead SNP of each window (trait 2 already aligned)
        betas = self.shared.select(
            "window_id",
            pl.col("SNP").alias("lead_snp_shared"),
            "BETA_1", "BETA_2"
        )
        df = self.windows.join(betas, on=["window_id", "lead_snp_shared"], how="left")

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

        print(f"Concordant windows: {df.filter(pl.col('direction') == 'concordant').height}")
        print(f"Discordant windows: {df.filter(pl.col('direction') == 'discordant').height}")
        self.windows = df
        return df

    def _standardise_shape(self):
        """ final windows + loci tables """

        # windows with no shared SNPs can't go downstream
        n_before = self.windows.height
        df = self.windows.drop_nulls("n_shared")
        print(f"Removed windows with no shared SNPs: {n_before - df.height}")

        df = df.select(
            "window_id", "locus_id", "folder",
            "CHR", "start", "end", "kb",
            "peak", "tag", "source",
            "methods", "n_methods", "n_shared",
            "direction",
            "lead_snp_1", "lead_p_1",
            "lead_snp_2", "lead_p_2",
            "lead_snp_shared", "lead_p_shared"
        )
        df = df.sort("CHR", "start", "peak")

        # loci: one row each, counting only the windows that survived
        counts = df.group_by("locus_id").agg(pl.len().alias("n_windows"))

        # peaks are counted from the member loci, not from the windows: a peak whose edges
        # match the locus is deduped into the locus window, and would be missed here
        peaks = self.members.group_by("locus_id").agg(pl.col("peak").max().alias("n_peaks"))
        counts = counts.join(peaks, on="locus_id", how="left")
        counts = counts.with_columns(pl.col("n_peaks").fill_null(0).cast(pl.Int64))
        loci = self.loci.with_columns(pl.col("methods").list.join(",").alias("methods"))
        loci = loci.join(counts, on="locus_id", how="inner")
        loci = loci.select(
            "locus_id",
            pl.col("CHR").cast(pl.Int64),
            pl.col("locus_start").alias("start"),
            pl.col("locus_end").alias("end"),
            "n_input_loci", "n_peaks", "n_windows",
            "methods"
        )
        loci = loci.sort("CHR", "start")

        # members, for the report: which method locus went where
        members = self.members.select(
            "method_locus_id", "method", "locus_id", "peak",
            "CHR", "start", "end", "method_direction"
        )
        members = members.sort("CHR", "start")

        # SNP files in genomic order too
        self.locus1 = self.locus1.sort("CHR", "BP")
        self.locus2 = self.locus2.sort("CHR", "BP")
        self.shared = self.shared.sort("CHR", "BP")

        print(f"Loci: {loci.height}")
        print(f"Windows: {df.height}")

        self.windows = df
        self.loci    = loci
        self.members = members
        return df

    def run(self):
        self._read_loci()
        self._merge_loci()
        self._find_peaks()
        self._make_windows()
        self._map_to_sumstats()
        self._align_shared()
        self._pick_leads()
        self._set_direction()
        self._standardise_shape()
        return self.windows
