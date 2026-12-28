#!/usr/bin/env python3
import argparse

import polars as pl
from sherlock_tools.loci.snp import SnpLoci


def main():
    """
    SNP-based loci (conjFDR / PLEIO / MTAG) for one trait pair
    - Inherits SnpLoci from sherlock-tools
    - Reads the PLINK2 .clumps file (SHERLOCK_CLUMP) + both traits' QC files
    - Merges nearby clumps into loci, maps the shared SNPs, picks the leads
    - Saves 4 files:
      <out>.<method>.loci.tsv      one row per locus
      <out>.<method>.shared.tsv    shared SNPs, both traits side by side (aligned to trait 1)
      <out>.<method>.<trait1>.tsv  trait 1 sumstats of those SNPs
      <out>.<method>.<trait2>.tsv  trait 2 sumstats of those SNPs
    """

    parser = argparse.ArgumentParser(description="sherlock SNP-based loci (conjFDR / PLEIO / MTAG)")
    parser.add_argument("--method", required=True, choices=["conjfdr", "pleio", "mtag"])
    parser.add_argument("--clumps", required=True, help="PLINK2 .clumps file (SHERLOCK_CLUMP)")
    parser.add_argument("--trait1", required=True, help="trait 1 name (output file name)")
    parser.add_argument("--trait2", required=True, help="trait 2 name (output file name)")
    parser.add_argument("--qc1", required=True, help="trait 1 QC file (.qc.tsv.gz)")
    parser.add_argument("--qc2", required=True, help="trait 2 QC file (.qc.tsv.gz)")
    parser.add_argument("--merge-kb", type=int, default=250, help="clumps closer than this -> one locus")
    parser.add_argument("--out", required=True, help="output prefix (pair id, e.g. AD_SCZ)")
    args = parser.parse_args()

    # rsIDs as text; an empty .clumps (header only) would read its numbers as text
    clumps = pl.read_csv(
        args.clumps,
        separator="\t",
        null_values=["NA"],
        schema_overrides={"ID": pl.String, "SP2": pl.String},
    )
    clumps = clumps.with_columns(pl.col("P").cast(pl.Float64))

    qc1 = pl.read_csv(args.qc1, separator="\t")
    qc2 = pl.read_csv(args.qc2, separator="\t")

    print(f"===== {args.out} {args.method} =====")
    print(f"Clumps in file: {clumps.height}")

    loci = SnpLoci(
        method   = args.method,
        clumps   = clumps,
        qc1      = qc1,
        qc2      = qc2,
        merge_kb = args.merge_kb,
    )
    loci.run()

    prefix = f"{args.out}.{args.method}"
    loci.clumps.write_csv(f"{prefix}.loci.tsv", separator="\t")
    loci.shared.write_csv(f"{prefix}.shared.tsv", separator="\t")
    loci.locus1.write_csv(f"{prefix}.{args.trait1}.tsv", separator="\t")
    loci.locus2.write_csv(f"{prefix}.{args.trait2}.tsv", separator="\t")


if __name__ == "__main__":
    main()
