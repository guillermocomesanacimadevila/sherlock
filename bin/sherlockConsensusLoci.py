#!/usr/bin/env python3
import argparse
import os

import polars as pl
from sherlock_tools.loci.consensus import ConsensusLoci


def read_method_loci(paths):
    """ <pair>.<method>.loci.tsv -> {method: df}, method taken from the file name """

    loci = {}

    for path in paths:
        name   = os.path.basename(path)
        parts  = name.split(".")
        method = parts[-3]            # <pair>.<method>.loci.tsv

        df = pl.read_csv(
            path,
            separator="\t",
            null_values=["NA"],
            schema_overrides={"block_id": pl.String, "locus_id": pl.String},
        )

        # the file says which method wrote it: check the name agreed
        if df.height > 0:
            in_file = df["method"][0]
            if in_file != method:
                raise ValueError(f"{name}: file name says '{method}', method column says '{in_file}'")

        print(f"{method}: {df.height} loci ({name})")
        loci[method] = df

    return loci


def write_empty(prefix, trait1, trait2):
    """ no loci at all -> header-only files so the step still has outputs """

    loci_cols   = ["locus_id", "CHR", "start", "end", "n_input_loci", "n_peaks", "n_windows", "methods"]
    window_cols = ["window_id", "locus_id", "folder", "CHR", "start", "end", "kb",
                   "peak", "tag", "source", "methods", "n_methods", "n_shared", "direction",
                   "lead_snp_1", "lead_p_1", "lead_snp_2", "lead_p_2",
                   "lead_snp_shared", "lead_p_shared"]
    member_cols = ["method_locus_id", "method", "locus_id", "peak",
                   "CHR", "start", "end", "method_direction"]
    snp_cols    = ["SNP", "CHR", "BP", "window_id"]

    pl.DataFrame(schema=loci_cols).write_csv(f"{prefix}.loci.tsv", separator="\t")
    pl.DataFrame(schema=window_cols).write_csv(f"{prefix}.windows.tsv", separator="\t")
    pl.DataFrame(schema=member_cols).write_csv(f"{prefix}.members.tsv", separator="\t")
    pl.DataFrame(schema=snp_cols).write_csv(f"{prefix}.shared.tsv", separator="\t")
    pl.DataFrame(schema=snp_cols).write_csv(f"{prefix}.{trait1}.tsv", separator="\t")
    pl.DataFrame(schema=snp_cols).write_csv(f"{prefix}.{trait2}.tsv", separator="\t")


def by_window(df):
    """ one frame per window_id """

    parts = {}

    for key, part in df.partition_by("window_id", as_dict=True).items():
        window_id = key[0] if isinstance(key, tuple) else key
        parts[window_id] = part

    return parts


def write_folders(loci, trait1, trait2):
    """ loci/<locus_id>/<folder>/<window_id>.{info,shared,<trait1>,<trait2>}.tsv """

    shared_parts = by_window(loci.shared)
    trait1_parts = by_window(loci.locus1)
    trait2_parts = by_window(loci.locus2)

    for row in loci.windows.iter_rows(named=True):
        window_id = row["window_id"]
        folder    = os.path.join("loci", row["locus_id"], row["folder"])
        os.makedirs(folder, exist_ok=True)

        info = loci.windows.filter(pl.col("window_id") == window_id)
        info.write_csv(os.path.join(folder, f"{window_id}.info.tsv"), separator="\t")

        shared_parts[window_id].write_csv(os.path.join(folder, f"{window_id}.shared.tsv"), separator="\t")
        trait1_parts[window_id].write_csv(os.path.join(folder, f"{window_id}.{trait1}.tsv"), separator="\t")
        trait2_parts[window_id].write_csv(os.path.join(folder, f"{window_id}.{trait2}.tsv"), separator="\t")

    print(f"Window folders written: {loci.windows.height}")


def main():
    """
    Consensus loci for one trait pair
    - Inherits ConsensusLoci from sherlock-tools
    - Reads every method's <pair>.<method>.loci.tsv + both traits' QC files
    - Merges them into loci, finds the peaks inside each, builds the windows
    - Saves 6 pair-level files:
      <out>.consensus.loci.tsv      one row per locus
      <out>.consensus.windows.tsv   one row per window (what downstream runs on)
      <out>.consensus.members.tsv   which method locus went into which locus / peak
      <out>.consensus.shared.tsv    shared SNPs of every window, both traits side by side
      <out>.consensus.<trait1>.tsv  trait 1 sumstats of those SNPs
      <out>.consensus.<trait2>.tsv  trait 2 sumstats of those SNPs
    - and one folder per window:
      loci/<locus_id>/<folder>/<window_id>.{info,shared,<trait1>,<trait2>}.tsv
    """

    parser = argparse.ArgumentParser(description="sherlock consensus loci")
    parser.add_argument("--loci", required=True, nargs="+", help="<pair>.<method>.loci.tsv files")
    parser.add_argument("--trait1", required=True, help="trait 1 name (output file name)")
    parser.add_argument("--trait2", required=True, help="trait 2 name (output file name)")
    parser.add_argument("--qc1", required=True, help="trait 1 QC file (.qc.tsv.gz)")
    parser.add_argument("--qc2", required=True, help="trait 2 QC file (.qc.tsv.gz)")
    parser.add_argument("--merge-kb", type=int, default=0, help="intervals closer than this -> merged")
    parser.add_argument("--snp-methods", default="conjfdr,pleio,mtag", help="methods that can narrow a locus")
    parser.add_argument("--out", required=True, help="output prefix (pair id, e.g. AD_SCZ)")
    args = parser.parse_args()

    print(f"===== {args.out} consensus =====")

    loci_in = read_method_loci(args.loci)
    prefix  = f"{args.out}.consensus"

    # every method empty -> nothing to merge
    if sum(df.height for df in loci_in.values()) == 0:
        print("No loci from any method: writing empty files")
        write_empty(prefix, args.trait1, args.trait2)
        return

    qc1 = pl.read_csv(args.qc1, separator="\t")
    qc2 = pl.read_csv(args.qc2, separator="\t")

    loci = ConsensusLoci(
        loci        = loci_in,
        qc1         = qc1,
        qc2         = qc2,
        merge_kb    = args.merge_kb,
        snp_methods = tuple(args.snp_methods.split(",")),
    )
    loci.run()

    loci.loci.write_csv(f"{prefix}.loci.tsv", separator="\t")
    loci.windows.write_csv(f"{prefix}.windows.tsv", separator="\t")
    loci.members.write_csv(f"{prefix}.members.tsv", separator="\t")
    loci.shared.write_csv(f"{prefix}.shared.tsv", separator="\t")
    loci.locus1.write_csv(f"{prefix}.{args.trait1}.tsv", separator="\t")
    loci.locus2.write_csv(f"{prefix}.{args.trait2}.tsv", separator="\t")

    write_folders(loci, args.trait1, args.trait2)


if __name__ == "__main__":
    main()
