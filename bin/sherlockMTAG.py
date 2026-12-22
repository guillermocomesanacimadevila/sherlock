#!/usr/bin/env python3
import argparse
import os
import subprocess
import polars as pl


def detect_hits(
    mtag_thresh: float,
    mtag_output: str,
    ):

    """
    Detect MTAG hits in ONE trait output (<out>_trait_1.txt or <out>_trait_2.txt)
    hit = mtag_pval < mtag_thresh
    """

    df = pl.read_csv(mtag_output, separator="\t")
    hits = df.filter(
        pl.col("mtag_pval") < mtag_thresh
    )

    return hits

def impute_z_score(
    sumstats: pl.DataFrame,
    se_col: str,
    beta_col: str,
    ) -> pl.DataFrame:

    sumstats = sumstats.with_columns(
        (pl.col(beta_col) / pl.col(se_col)).alias("Z")
    )

    # SE = 0 etc -> inf/NaN Z
    n_before = sumstats.height
    sumstats = sumstats.filter(pl.col("Z").is_finite())
    print(f"Removed non-finite Z: {n_before - sumstats.height}")

    return sumstats

def make_z_file(
    trait,
    sumstats: str, # QC file (.qc.tsv.gz)
    out: str,
    ):

    """
    MTAG input for one trait: SNP CHR BP A1 A2 Z N P FRQ
    -----
    No allele flipping here: MTAG flips trait 2 to trait 1's A1 itself
    (Z sign + FRQ -> 1 - FRQ) and only drops real mismatches.
    """

    df = pl.read_csv(sumstats, separator="\t")

    if "FRQ" not in df.columns:
        raise SystemExit(f"{trait}: no FRQ column in QC output (set freq_col in gwas_pair.csv); MTAG needs it")

    df = impute_z_score(df, "SE", "BETA")

    # QC aligns BETA to the risk allele -> every Z > 0 -> MTAG's munge stops (median Z must be ~0)
    # put alleles in a fixed (alphabetical) order instead; flip Z + FRQ where swapped
    swap = pl.col("A1") > pl.col("A2")
    df = df.with_columns(
        pl.when(swap).then(pl.col("A2")).otherwise(pl.col("A1")).alias("A1"),
        pl.when(swap).then(pl.col("A1")).otherwise(pl.col("A2")).alias("A2"),
        pl.when(swap).then(-pl.col("Z")).otherwise(pl.col("Z")).alias("Z"),
        pl.when(swap).then(1 - pl.col("FRQ")).otherwise(pl.col("FRQ")).alias("FRQ"),
    )
    print(f"{trait} median Z: {df['Z'].median():.3f}")
    print(f"{trait} rows after Z: {df.height}")

    zfile = f"{out}.{trait}.z.txt"
    df.select("SNP", "CHR", "BP", "A1", "A2", "Z", "N", "P", "FRQ").write_csv(zfile, separator="\t")

    return zfile

def mtag(
    trait1_sumstats: str,
    trait2_sumstats: str,
    ldsc_ref: str,
    n_cores: int,
    out: str
    ):

    """ Run MTAG on 2 traits (+ max FDR) -> mtag """

    # MTAG needs a "/" in --out (else it crashes on its outdir regex)
    if "/" not in out:
        out = f"./{out}"

    cmd = [
        "mtag",
        "--sumstats", f"{trait1_sumstats},{trait2_sumstats}",
        "--snp_name", "SNP",
        "--chr_name", "CHR",
        "--bpos_name", "BP",
        "--a1_name", "A1",
        "--a2_name", "A2",
        "--eaf_name", "FRQ",
        "--n_name", "N",
        "--p_name", "P",
        "--z_name", "Z",
        "--ld_ref_panel", ldsc_ref.rstrip("/") + "/",
        "--fdr",
        "--cores", str(n_cores),
        "--out", out,
        "--stream_stdout",
    ]
    subprocess.run(cmd, check=True)

    # MTAG exits 0 even when it fails -> check the outputs exist
    if not os.path.exists(f"{out}_trait_1.txt"):
        raise SystemExit(f"MTAG failed: no {out}_trait_1.txt (see {out}.log)")

    return f"{out}_trait_1.txt", f"{out}_trait_2.txt", f"{out}.log"

def combine_results(
    trait1_output: str, # <out>_trait_1.txt
    trait2_output: str, # <out>_trait_2.txt
    hits1: pl.DataFrame, # detect_hits on trait 1
    hits2: pl.DataFrame, # detect_hits on trait 2
    out: str,
    mtag_thresh: float,
    ):

    """
    Final table: one row per SNP, both traits side by side
    SNP CHR BP A1 A2 Z1 N1 FRQ1 mtag_beta1 mtag_se1 mtag_z1 mtag_pval1
                     Z2 N2 FRQ2 mtag_beta2 mtag_se2 mtag_z2 mtag_pval2 hit direction mtag_pval_min
    -----
    CHR BP A1 A2 come from trait 1 in both MTAG files -> kept once
    hit: trait1 / trait2 / both (mtag_pval < mtag_thresh), null if neither
    direction: sign of input Z1 * Z2 (on trait 1's A1)
    mtag_pval_min: smaller of mtag_pval1 / mtag_pval2 (loci step clumps MTAG once on this)
    """

    t1 = pl.read_csv(trait1_output, separator="\t")
    t2 = pl.read_csv(trait2_output, separator="\t")

    t1 = t1.rename({
        "Z": "Z1",
        "N": "N1",
        "FRQ": "FRQ1",
        "mtag_beta": "mtag_beta1",
        "mtag_se": "mtag_se1",
        "mtag_z": "mtag_z1",
        "mtag_pval": "mtag_pval1",
    })

    t2 = t2.select(
        "SNP", "Z", "N", "FRQ", "mtag_beta", "mtag_se", "mtag_z", "mtag_pval"
    ).rename({
        "Z": "Z2",
        "N": "N2",
        "FRQ": "FRQ2",
        "mtag_beta": "mtag_beta2",
        "mtag_se": "mtag_se2",
        "mtag_z": "mtag_z2",
        "mtag_pval": "mtag_pval2",
    })

    res = t1.join(t2, on="SNP", how="inner")

    # hit in trait 1 / trait 2 / both
    in1 = pl.col("SNP").is_in(hits1["SNP"].implode())
    in2 = pl.col("SNP").is_in(hits2["SNP"].implode())

    res = res.with_columns(
        pl.when(in1 & in2).then(pl.lit("both"))
        .when(in1).then(pl.lit("trait1"))
        .when(in2).then(pl.lit("trait2"))
        .otherwise(None)
        .alias("hit")
    )

    # same sign in both input GWAS (on trait 1's A1)?
    res = res.with_columns(
        pl.when((pl.col("Z1") * pl.col("Z2")) > 0)
        .then(pl.lit("concordant"))
        .otherwise(pl.lit("discordant"))
        .alias("direction")
    )

    # smallest MTAG p of the two traits (loci step clumps MTAG once on this)
    res = res.with_columns(
        pl.min_horizontal("mtag_pval1", "mtag_pval2").alias("mtag_pval_min")
    )

    res = res.sort("CHR", "BP")

    passed = res.filter(pl.col("hit").is_not_null())
    print(f"SNPs tested: {res.height}")
    print(f"SNPs with mtag_pval < {mtag_thresh}: {passed.height}")
    print(f"  trait 1 only: {passed.filter(pl.col('hit') == 'trait1').height}")
    print(f"  trait 2 only: {passed.filter(pl.col('hit') == 'trait2').height}")
    print(f"  both: {passed.filter(pl.col('hit') == 'both').height}")

    res.write_csv(f"{out}.mtag.all.tsv", separator="\t")
    passed.write_csv(f"{out}.mtag.pass.tsv", separator="\t")

    return res

def main():
    p = argparse.ArgumentParser(description="MTAG for one trait pair (sherlock pleio step)")
    p.add_argument("--trait1", required=True)
    p.add_argument("--trait2", required=True)
    p.add_argument("--trait1_sumstats", required=True, help="QC file (.qc.tsv.gz)")
    p.add_argument("--trait2_sumstats", required=True, help="QC file (.qc.tsv.gz)")
    p.add_argument("--ldsc_ref", required=True, help="eur_w_ld_chr folder")
    p.add_argument("--mtag_thresh", type=float, default=5e-8, help="mtag_pval cut-off for the pass file")
    p.add_argument("--n_cores", type=int, default=1)
    p.add_argument("--out", required=True)
    parser = p.parse_args()
    zfile1 = make_z_file(parser.trait1, parser.trait1_sumstats, parser.out)
    zfile2 = make_z_file(parser.trait2, parser.trait2_sumstats, parser.out)
    trait1_output, trait2_output, log = mtag(zfile1, zfile2, parser.ldsc_ref, parser.n_cores, f"{parser.out}.mtag")
    hits1 = detect_hits(parser.mtag_thresh, trait1_output)
    hits2 = detect_hits(parser.mtag_thresh, trait2_output)
    combine_results(trait1_output, trait2_output, hits1, hits2, parser.out, parser.mtag_thresh)

if __name__ == "__main__":
    main()