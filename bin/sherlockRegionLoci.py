#!/usr/bin/env python3
import argparse

import polars as pl
from sherlock_tools.loci.region import RegionLoci


# corrected p columns (both R scripts write these, per pair)
P_COLS = {
    "fdr":  "rg_p_fdr",
    "bonf": "rg_p_bonf",
}

# column names in each method's output (bin/sherlockHDL-L.R, bin/sherlockLAVA.R)
METHOD_COLS = {
    "hdll": {
        "rg_col":    "rg",
        "n_col":     "n_snps_ref",
        "start_col": "start_grch37",
        "stop_col":  "stop_grch37",
    },
    "lava": {
        "rg_col":    "rho",
        "n_col":     "n_snps",
        "start_col": "start",
        "stop_col":  "stop",
    },
}


def main():

    """
    Region-based loci (HDL-L / LAVA) for one trait pair
    - Inherits RegionLoci from sherlock-tools
    - Reads the method's block results + both traits' QC files
    - Keeps significant blocks, lifts them to the QC build, maps shared SNPs
    - Saves 4 files:
      <out>.<method>.loci.tsv      one row per locus
      <out>.<method>.shared.tsv    shared SNPs, both traits side by side (aligned to trait 1)
      <out>.<method>.<trait1>.tsv  trait 1 sumstats of those SNPs
      <out>.<method>.<trait2>.tsv  trait 2 sumstats of those SNPs
    """

    parser = argparse.ArgumentParser(description="sherlock region-based loci (HDL-L / LAVA)")
    parser.add_argument("--method", required=True, choices=["hdll", "lava"])
    parser.add_argument("--results", required=True, help="HDL-L .hdll.tsv / LAVA .lava_bivar.tsv")
    parser.add_argument("--trait1", required=True, help="trait 1 name (output file name)")
    parser.add_argument("--trait2", required=True, help="trait 2 name (output file name)")
    parser.add_argument("--qc1", required=True, help="trait 1 QC file (.qc.tsv.gz)")
    parser.add_argument("--qc2", required=True, help="trait 2 QC file (.qc.tsv.gz)")
    parser.add_argument("--target-build", required=True, choices=["GRCh37", "GRCh38"], help="build of the QC files")
    parser.add_argument("--ref-build", default="GRCh37", choices=["GRCh37", "GRCh38"], help="build of the block coordinates")
    parser.add_argument("--chain-file", default=None, help="ref-build -> target-build chain (only if they differ)")
    parser.add_argument("--p-correction", default="fdr", choices=["fdr", "bonf"], help="significance on rg_p_fdr / rg_p_bonf")
    parser.add_argument("--p-thresh", type=float, default=0.05)
    parser.add_argument("--min-coverage", type=float, default=0.5)
    parser.add_argument("--out", required=True, help="output prefix (pair id, e.g. AD_SCZ)")
    args = parser.parse_args()

    # block_id as text: HDL-L "22.10" would otherwise become the number 22.1
    results = pl.read_csv(
        args.results,
        separator="\t",
        null_values=["NA"],
        schema_overrides={"block_id": pl.String},
    )

    # numbers as numbers: an all-NA column (e.g. no FDR) or an empty file is read as text
    p_col = P_COLS[args.p_correction]
    cols  = METHOD_COLS[args.method]
    results = results.with_columns(
        pl.col(p_col).cast(pl.Float64),
        pl.col(cols["rg_col"]).cast(pl.Float64),
        pl.col(cols["n_col"]).cast(pl.Float64),
        pl.col(cols["start_col"]).cast(pl.Int64),
        pl.col(cols["stop_col"]).cast(pl.Int64),
    )
    qc1 = pl.read_csv(args.qc1, separator="\t")
    qc2 = pl.read_csv(args.qc2, separator="\t")

    print(f"===== {args.out} {args.method} =====")
    print(f"Blocks in results: {results.height}")

    loci = RegionLoci(
        method       = args.method,
        results      = results,
        qc1          = qc1,
        qc2          = qc2,
        p_col        = p_col,
        target_build = args.target_build,
        ref_build    = args.ref_build,
        chain_file   = args.chain_file,
        p_thresh     = args.p_thresh,
        min_coverage = args.min_coverage,
        **cols,
    )
    loci.run()

    prefix = f"{args.out}.{args.method}"
    loci.results.write_csv(f"{prefix}.loci.tsv", separator="\t")
    loci.shared.write_csv(f"{prefix}.shared.tsv", separator="\t")
    loci.locus1.write_csv(f"{prefix}.{args.trait1}.tsv", separator="\t")
    loci.locus2.write_csv(f"{prefix}.{args.trait2}.tsv", separator="\t")


if __name__ == "__main__":
    main()
