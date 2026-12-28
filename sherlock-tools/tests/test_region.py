import polars as pl

from sherlock_tools.loci.region import RegionLoci

import pytest


# python3.12 -m pytest -q tests/test_region.py
# toy pair: 4 LD blocks, both traits in the same build (GRCh37 -> no liftover, no chain file)
# 2.1 -> not significant (dropped)
# 2.2 -> no shared SNPs inside it (dropped at the end)
# rs9 -> trait 1 only (not shared)
# rs3 -> alleles swapped in trait 2 (flipped)

QC_COLS = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N", "FRQ"]

QC1_ROWS = [
    # SNP     CHR  BP        A1   A2   BETA    SE      P       N        FRQ
    ("rs1",   1,   1_000,    "A", "G",  0.10,  0.01,   1e-5,   100_000, 0.30),
    ("rs2",   1,   2_000,    "A", "G",  0.20,  0.01,   1e-9,   100_000, 0.30),
    ("rs3",   1,   3_000,    "A", "G",  0.15,  0.01,   1e-6,   100_000, 0.30),
    ("rs9",   1,   3_200,    "A", "G",  0.10,  0.01,   1e-3,   100_000, 0.30),
    ("rs4",   1,   500_000,  "C", "T", -0.10,  0.01,   1e-5,   100_000, 0.40),
    ("rs5",   1,   501_000,  "C", "T", -0.20,  0.01,   1e-8,   100_000, 0.40),
    ("rs6",   1,   502_000,  "C", "T", -0.15,  0.01,   1e-6,   100_000, 0.40),
    ("rs7",   2,   1_000,    "A", "G",  0.30,  0.01,   1e-7,   100_000, 0.20),
]

QC2_ROWS = [
    ("rs1",   1,   1_000,    "A", "G",  0.05,  0.01,   1e-4,   150_000, 0.31),
    ("rs2",   1,   2_000,    "A", "G",  0.08,  0.01,   1e-7,   150_000, 0.31),
    ("rs3",   1,   3_000,    "G", "A", -0.06,  0.01,   1e-5,   150_000, 0.69),
    ("rs4",   1,   500_000,  "C", "T",  0.05,  0.01,   1e-4,   150_000, 0.41),
    ("rs5",   1,   501_000,  "C", "T",  0.09,  0.01,   1e-6,   150_000, 0.41),
    ("rs6",   1,   502_000,  "C", "T",  0.07,  0.01,   1e-5,   150_000, 0.41),
    ("rs7",   2,   1_000,    "A", "G",  0.20,  0.01,   1e-6,   150_000, 0.21),
]

# one row per LD block, like bin/sherlockHDL-L.R writes
BLOCK_COLS = ["block_id", "chr", "start", "stop", "rg", "rg_p_fdr", "n_snps_ref"]

BLOCK_ROWS = [
    # block_id  chr  start     stop      rg     rg_p_fdr  n_snps_ref
    ("1.1",     1,   500,      3_500,     0.40,  1e-4,     4),   # rs1 rs2 rs3 (+ rs9, trait 1 only)
    ("1.2",     1,   499_000,  503_000,  -0.30,  1e-3,     10),  # rs4 rs5 rs6 -> coverage 0.3
    ("2.1",     2,   500,      2_500,     0.20,  0.50,     3),   # not significant
    ("2.2",     2,   900_000,  950_000,   0.10,  1e-3,     5),   # no SNPs inside
]


@pytest.fixture
def qc1():
    return pl.DataFrame(QC1_ROWS, schema=QC_COLS, orient="row")


@pytest.fixture
def qc2():
    return pl.DataFrame(QC2_ROWS, schema=QC_COLS, orient="row")


@pytest.fixture
def blocks():
    return pl.DataFrame(BLOCK_ROWS, schema=BLOCK_COLS, orient="row")


@pytest.fixture
def make_loci(blocks, qc1, qc2):
    # factory -> each test can override any arg
    def _make(**kwargs):
        args = dict(
            method="hdll",
            results=blocks,
            qc1=qc1,
            qc2=qc2,
            p_col="rg_p_fdr",
            rg_col="rg",
            n_col="n_snps_ref",
            start_col="start",
            stop_col="stop",
            target_build="GRCh37",
            ref_build="GRCh37",
        )
        args.update(kwargs)
        return RegionLoci(**args)
    return _make


# ----------------------------------------------------------- _keep_significant

def test_keep_significant_drops_blocks_over_the_threshold(make_loci):
    df = make_loci()._keep_significant()
    assert df.height == 3
    assert "2.1" not in df["block_id"].to_list()


def test_keep_significant_honours_p_thresh(make_loci):
    df = make_loci(p_thresh=1e-3)._keep_significant()
    assert df["block_id"].to_list() == ["1.1"]


# ---------------------------------------------------------------- _lift_blocks

def test_lift_blocks_copies_edges_when_builds_match(make_loci):
    loci = make_loci()
    loci._keep_significant()
    df = loci._lift_blocks()
    assert df["block_start"].to_list() == df["ref_start"].to_list()
    assert df["block_stop"].to_list() == df["ref_stop"].to_list()
    assert df["ref_build"].to_list() == ["GRCh37"] * 3


def test_lift_blocks_needs_a_chain_file_when_builds_differ(make_loci):
    loci = make_loci(target_build="GRCh38")
    loci._keep_significant()
    with pytest.raises(ValueError, match="chain file"):
        loci._lift_blocks()


# ------------------------------------------------------------- _map_to_sumstats

def test_map_to_sumstats_keeps_only_shared_snps(make_loci):
    loci = make_loci()
    loci._keep_significant()
    loci._lift_blocks()
    df = loci._map_to_sumstats()
    # rs9 is in trait 1 only
    assert "rs9" not in loci.shared["SNP"].to_list()
    assert df.filter(pl.col("block_id") == "1.1")["n_shared"][0] == 3
    assert df.filter(pl.col("block_id") == "1.2")["n_shared"][0] == 3


def test_map_to_sumstats_leaves_empty_blocks_null(make_loci):
    loci = make_loci()
    loci._keep_significant()
    loci._lift_blocks()
    df = loci._map_to_sumstats()
    assert df.filter(pl.col("block_id") == "2.2")["n_shared"][0] is None


# ---------------------------------------------------------------- _align_shared

def test_align_shared_flips_swapped_trait2(make_loci):
    loci = make_loci()
    loci._keep_significant()
    loci._lift_blocks()
    loci._map_to_sumstats()
    loci._align_shared()

    rs3 = loci.shared.filter(pl.col("SNP") == "rs3")
    assert rs3["A1"][0] == "A"                      # trait 1's alleles kept
    assert rs3["BETA_2"][0] == pytest.approx(0.06)  # -0.06 flipped
    assert rs3["FRQ_2"][0] == pytest.approx(0.31)   # 1 - 0.69
    assert "A1_2" not in loci.shared.columns


# ----------------------------------------------------------------- _flag_blocks

def test_flag_blocks_marks_low_coverage(make_loci):
    loci = make_loci()
    loci._keep_significant()
    loci._lift_blocks()
    loci._map_to_sumstats()
    loci._align_shared()
    df = loci._flag_blocks()

    first  = df.filter(pl.col("block_id") == "1.1")
    second = df.filter(pl.col("block_id") == "1.2")
    assert first["coverage"][0] == pytest.approx(0.75)    # 3 of 4
    assert first["low_coverage"][0] is False
    assert second["coverage"][0] == pytest.approx(0.30)   # 3 of 10
    assert second["low_coverage"][0] is True


def test_flag_blocks_flags_blocks_with_no_shared_snps(make_loci):
    loci = make_loci()
    loci._keep_significant()
    loci._lift_blocks()
    loci._map_to_sumstats()
    loci._align_shared()
    df = loci._flag_blocks()
    assert df.filter(pl.col("block_id") == "2.2")["low_coverage"][0] is True


# ------------------------------------------------------------------ _pick_leads

def test_pick_leads_per_trait_and_shared(make_loci):
    loci = make_loci()
    loci._keep_significant()
    loci._lift_blocks()
    loci._map_to_sumstats()
    loci._align_shared()
    loci._flag_blocks()
    df = loci._pick_leads()

    first = df.filter(pl.col("block_id") == "1.1")
    assert first["lead_snp_1"][0] == "rs2"       # lowest P_1
    assert first["lead_snp_2"][0] == "rs2"       # lowest P_2
    assert first["lead_snp_shared"][0] == "rs2"  # lowest max(P_1, P_2)


# --------------------------------------------------------------- _set_direction

def test_set_direction_follows_the_sign_of_rg(make_loci):
    out = make_loci().run()
    assert out.filter(pl.col("block_id") == "1.1")["direction"][0] == "concordant"
    assert out.filter(pl.col("block_id") == "1.2")["direction"][0] == "discordant"


# ------------------------------------------------------------ _standardise_shape

def test_standardise_shape_columns_and_order(make_loci):
    out = make_loci().run()
    assert out.columns == [
        "locus_id", "method", "block_id",
        "CHR", "start", "end", "n_shared",
        "ref_build", "ref_start", "ref_stop",
        "rg", "p", "direction",
        "lead_snp_1", "lead_p_1",
        "lead_snp_2", "lead_p_2",
        "lead_snp_shared", "lead_p_shared",
        "coverage", "low_coverage",
    ]
    assert out["locus_id"].to_list() == ["hdll:1.1", "hdll:1.2"]
    assert out.equals(out.sort("CHR", "start"))


def test_standardise_shape_drops_blocks_with_no_shared_snps(make_loci):
    out = make_loci().run()
    assert "2.2" not in out["block_id"].to_list()


def test_run_sorts_the_snp_files(make_loci):
    loci = make_loci()
    loci.run()
    assert loci.locus1.equals(loci.locus1.sort("CHR", "BP"))
    assert loci.locus2.equals(loci.locus2.sort("CHR", "BP"))
    assert loci.shared.equals(loci.shared.sort("CHR", "BP"))


def test_run_on_no_significant_blocks(make_loci):
    out = make_loci(p_thresh=1e-9).run()
    assert out.height == 0
