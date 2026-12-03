from importlib.resources import files

import polars as pl 


class BuildDetector:

    """ Universal genome build detector object """

    def __init__(
            self,
            sumstats: pl.DataFrame,
            snp_col: str,
            chr_col: str,
            pos_col: str,
            a1_col: str | None = None,
            a2_col: str | None = None,
            match_thresh: float = 0.95,
            mismatch_thresh: float = 0.05,
            min_snps: int = 1000,
        ):

        # input
        self.sumstats = sumstats

        # colnames + thresh
        self.snp_col = snp_col
        self.pos_col = pos_col
        self.chr_col = chr_col
        self.a1_col = a1_col
        self.a2_col = a2_col
        self.match_thresh = match_thresh
        self.mismatch_thresh = mismatch_thresh
        self.min_snps = min_snps    # fewest matched SNPs to trust the rates

        # filled in by the methods
        self.reference = None
        self.match_rates = {}
        self.build = None

    def _load_reference(self):
        """ Load hm3-imputed reference .parquet file """
        path = files("sherlock_tools.genome") / "data" / "hm3_builds.parquet"
        if not path.is_file():
            raise FileNotFoundError("hm3_builds.parquet not found in sherlock_tools; reinstall sherlock-tools")
        ref = pl.read_parquet(path, columns=["SNP", "CHR", "BP_GRCh37", "BP_GRCh38", "A1", "A2"])
        ref = ref.with_columns(pl.col("CHR").cast(pl.String))
        print(f"Reference SNPs loaded: {ref.height}")
        self.reference = ref
        return ref

    def _match_by_rsid(self):
        """
        df1 = self.sumstats
        df2 = self.reference
        -> df2 (left join) -> df1 ON 'SNP'
        ---
        ensure chr == same and sumstats.with_columns(pl.col("CHR").cast(pl.String))
        Compare df1[pos_col] to ref["POS_GRCH37"] ref["POS_GRCH38"]
        Impute 2 match rates:
        count = 0
        match_rate_grch37 = pl.Int64 (SNPs where the position == the same in GRCh37 col in ref) 
        match_rate_grch38 = pl.Int64 (SNPs where the position == the same in GRCh38 col in ref) 
        ratio37, ratio38 = (match_rate_grch37 / shared.height[0]), (match_rate_grch38 / shared.height[0]) 
        return bool
        """
        user = self.sumstats.select(
            pl.col(self.snp_col).cast(pl.String).alias("SNP"),
            pl.col(self.chr_col).cast(pl.String).str.replace(r"(?i)^chr", "").alias("CHR_user"),
            pl.col(self.pos_col).cast(pl.Int64, strict=False).alias("POS_user"),
        ).drop_nulls()

        matched = user.join(self.reference, on="SNP", how="inner")
        n_matched = matched.height
        print(f"SNPs matched to reference by rsID: {n_matched}")

        if n_matched == 0:
            self.match_rates = {"method": "rsid", "n_matched": 0, "GRCh37": None, "GRCh38": None}
            return self.match_rates

        same_chr = pl.col("CHR_user") == pl.col("CHR")
        rates = matched.select(
            (same_chr & (pl.col("POS_user") == pl.col("BP_GRCh37"))).mean().alias("GRCh37"),
            (same_chr & (pl.col("POS_user") == pl.col("BP_GRCh38"))).mean().alias("GRCh38"),
        ).row(0, named=True)

        print(f"Match rate GRCh37: {rates['GRCh37']:.3f}")
        print(f"Match rate GRCh38: {rates['GRCh38']:.3f}")

        self.match_rates = {"method": "rsid", "n_matched": n_matched, "GRCh37": rates["GRCh37"], "GRCh38": rates["GRCh38"]}
        return self.match_rates

    def _match_by_position(self):
        cols = [
            pl.col(self.chr_col).cast(pl.String).str.replace(r"(?i)^chr", "").alias("CHR"),
            pl.col(self.pos_col).cast(pl.Int64, strict=False).alias("POS_user"),
        ]
        if self.a1_col is not None and self.a2_col is not None:
            cols.append(pl.col(self.a1_col).cast(pl.String).str.to_uppercase().alias("A1_user"))
            cols.append(pl.col(self.a2_col).cast(pl.String).str.to_uppercase().alias("A2_user"))
        else:
            print("WARNING: no allele columns given, matching on position only")

        user = self.sumstats.select(cols).drop_nulls()

        hits37 = user.join(self.reference, left_on=["CHR", "POS_user"], right_on=["CHR", "BP_GRCh37"], how="inner")
        hits38 = user.join(self.reference, left_on=["CHR", "POS_user"], right_on=["CHR", "BP_GRCh38"], how="inner")

        if self.a1_col is not None and self.a2_col is not None:
            same_alleles = (
                ((pl.col("A1_user") == pl.col("A1")) & (pl.col("A2_user") == pl.col("A2"))) |
                ((pl.col("A1_user") == pl.col("A2")) & (pl.col("A2_user") == pl.col("A1")))
            )
            hits37 = hits37.filter(same_alleles)
            hits38 = hits38.filter(same_alleles)

        n37 = hits37.height
        n38 = hits38.height
        n_matched = n37 + n38
        print(f"SNPs matched to reference by position: GRCh37 {n37}, GRCh38 {n38}")

        if n_matched == 0:
            self.match_rates = {"method": "position", "n_matched": 0, "GRCh37": None, "GRCh38": None}
            return self.match_rates

        rate37 = n37 / n_matched
        rate38 = n38 / n_matched
        print(f"Match rate GRCh37: {rate37:.3f}")
        print(f"Match rate GRCh38: {rate38:.3f}")

        self.match_rates = {"method": "position", "n_matched": n_matched, "GRCh37": rate37, "GRCh38": rate38}
        return self.match_rates

    def detect(self):
        self._load_reference()

        rates = self._match_by_rsid()
        if rates["n_matched"] < self.min_snps:
            print(f"Too few rsID matches ({rates['n_matched']} < {self.min_snps}), trying position matching")
            rates = self._match_by_position()

        if rates["n_matched"] < self.min_snps:
            raise ValueError(
                f"Can't detect genome build: only {rates['n_matched']} SNPs matched the reference "
                f"(need {self.min_snps})."
            )

        rate37 = rates["GRCh37"]
        rate38 = rates["GRCh38"]

        if rate37 >= self.match_thresh and rate38 <= self.mismatch_thresh:
            self.build = "GRCh37"
        elif rate38 >= self.match_thresh and rate37 <= self.mismatch_thresh:
            self.build = "GRCh38"
        else:
            raise ValueError(
                f"Can't detect genome build ({rates['method']} matching, {rates['n_matched']} SNPs): "
                f"GRCh37 rate {rate37:.3f}, GRCh38 rate {rate38:.3f}. "
                f"Need one >= {self.match_thresh} and the other <= {self.mismatch_thresh}."
            )

        print(f"Detected genome build: {self.build}")
        return self.build
