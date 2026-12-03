from pathlib import Path
import polars as pl
from sherlock_tools.preprocessing.qc import QualityControl


def extract_hm3_parquet(ldsc_dir: Path):
    files = []
    for chrom in range(1, 23):
        files.append(Path(ldsc_dir).expanduser() / f"{chrom}.l2.ldscore.gz")
    # print(files)
    # print(len(files))

    rows = []
    for file in files:
        df = pl.read_csv(file, separator="\t", columns=["CHR", "SNP", "BP"])
        for row in df.iter_rows(named=True):
            rows.append(row)

    dataframe = pl.DataFrame(rows).rename({"BP": "BP_GRCh37"})
    print(dataframe.height)
    return dataframe

def read_hm3_snplist(snplist: Path):
    df = pl.read_csv(Path(snplist).expanduser(), separator="\t")
    print(df.height)
    return df

def clean_hm3(hm3: pl.DataFrame):
    # duplicate rsIDs -> drop all copies (same rule as QC)
    n_before = hm3.height
    hm3 = hm3.filter(~pl.col("SNP").is_duplicated())
    print(f"Removed duplicate SNPs: {n_before - hm3.height}")
    print(f"Rows after duplicate SNPs: {hm3.height}")

    # two rsIDs at the same position -> drop all copies
    n_before = hm3.height
    hm3 = hm3.filter(~pl.struct(["CHR", "BP_GRCh37"]).is_duplicated())
    print(f"Removed duplicate positions: {n_before - hm3.height}")
    print(f"Rows after duplicate positions: {hm3.height}")

    # palindromic SNPs (A/T, C/G) -> alleles can't confirm a position match
    n_before = hm3.height
    palindromic = (
        ((pl.col("A1") == "A") & (pl.col("A2") == "T")) |
        ((pl.col("A1") == "T") & (pl.col("A2") == "A")) |
        ((pl.col("A1") == "C") & (pl.col("A2") == "G")) |
        ((pl.col("A1") == "G") & (pl.col("A2") == "C"))
    )
    hm3 = hm3.filter(~palindromic)
    print(f"Removed palindromic SNPs: {n_before - hm3.height}")
    print(f"Rows after palindromic SNPs: {hm3.height}")

    return hm3


def liftover_hm3(hm3: pl.DataFrame, chain_file: Path):
    # QualityControl._liftover overwrites pos_col and expects CHR as string
    hm3 = hm3.with_columns(
        pl.col("CHR").cast(pl.String),
        pl.col("BP_GRCh37").alias("BP_GRCh38"),
    )
    qc = QualityControl(
        sumstats=hm3,
        snp_col="SNP", chr_col="CHR", pos_col="BP_GRCh38",
        a1_col="A1", a2_col="A2",
        beta_col="BETA", se_col="SE", pval_col="P",   # not used by _liftover
        maf_thresh=0.0, trait_type="quant",            # not used by _liftover
        genome_build="GRCh37", target_genome_build="GRCh38",
        chain_file=str(Path(chain_file).expanduser()),
    )
    hm3 = qc._liftover()
    return hm3.with_columns(pl.col("CHR").cast(pl.Int64))


def drop_same_position(hm3: pl.DataFrame):
    # same position in both builds -> can't tell the builds apart
    n_before = hm3.height
    hm3 = hm3.filter(pl.col("BP_GRCh37") != pl.col("BP_GRCh38"))
    print(f"Removed SNPs with same position in both builds: {n_before - hm3.height}")
    print(f"Rows after same position: {hm3.height}")
    return hm3


if __name__ == "__main__":
    df = extract_hm3_parquet(Path("~/bioinformatics/drugMR/dat/ldsc/eur_w_ld_chr"))
    df2 = read_hm3_snplist(Path("~/bioinformatics/drugMR/dat/ldsc/eur_w_ld_chr/w_hm3.snplist"))
    df3 = df.join(df2, on="SNP", how="inner")
    df4 = clean_hm3(df3)
    df5 = liftover_hm3(df4, Path("~/bioinformatics/drugMR/dat/ref/liftover/hg19ToHg38.over.chain"))
    df5 = drop_same_position(df5)

    # final ruler: GRCh37 + GRCh38 positions, written only here
    df5 = df5.select(["SNP", "CHR", "BP_GRCh37", "BP_GRCh38", "A1", "A2"]).sort(["CHR", "BP_GRCh37"])
    out = Path(__file__).resolve().parent.parent / "src" / "sherlock_tools" / "genome" / "data" / "hm3_builds.parquet"
    out.parent.mkdir(parents=True, exist_ok=True)
    df5.write_parquet(out)
    print(f"Wrote {df5.height} rows to {out}")
    print(df5.head())