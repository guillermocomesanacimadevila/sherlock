import polars as pl

from sherlock_tools.loci.snp import SnpLoci

import pytest


# python3.12 -m pytest -q tests/test_snp.py
# toy pair: chr1 has 2 clumps far apart, chr2 has 1
# rs9  -> trait 1 only (dropped: not shared)
# rs3  -> alleles swapped in trait 2 (flipped)
# rs8  -> alleles don't match in either order (dropped)

QC_COLS = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N", "FRQ"]

QC1_ROWS = [
    # SNP     CHR  BP        A1   A2   BETA    SE      P       N        FRQ
    ("rs1",   1,   1_000,    "A", "G",  0.10,  0.01,   1e-5,   100_000, 0.30),
    ("rs2",   1,   2_000,    "A", "G",  0.20,  0.01,   1e-9,   100_000, 0.30),
    ("rs3",   1,   3_000,    "A", "G",  0.15,  0.01,   1e-6,   100_000, 0.30),
    ("rs9",   1,   4_000,    "A", "G",  0.10,  0.01,   1e-3,   100_000, 0.30),
    ("rs4",   1,   500_000,  "C", "T", -0.10,  0.01,   1e-5,   100_000, 0.40),
    ("rs5",   1,   501_000,  "C", "T", -0.20,  0.01,   1e-8,   100_000, 0.40),
    ("rs6",   1,   502_000,  "C", "T", -0.15,  0.01,   1e-6,   100_000, 0.40),
    ("rs7",   2,   1_000,    "A", "G",  0.30,  0.01,   1e-7,   100_000, 0.20),
    ("rs8",   2,   2_000,    "A", "G",  0.10,  0.01,   1e-2,   100_000, 0.20),
]

QC2_ROWS = [
    # same SNPs except rs9; rs3 swapped; rs8 alleles match neither order
    ("rs1",   1,   1_000,    "A", "G",  0.05,  0.01,   1e-4,   150_000, 0.31),
    ("rs2",   1,   2_000,    "A", "G",  0.08,  0.01,   1e-7,   150_000, 0.31),
    ("rs3",   1,   3_000,    "G", "A", -0.06,  0.01,   1e-5,   150_000, 0.69),
    ("rs4",   1,   500_000,  "C", "T",  0.05,  0.01,   1e-4,   150_000, 0.41),
    ("rs5",   1,   501_000,  "C", "T",  0.09,  0.01,   1e-6,   150_000, 0.41),
    ("rs6",   1,   502_000,  "C", "T",  0.07,  0.01,   1e-5,   150_000, 0.41),
    ("rs7",   2,   1_000,    "A", "G",  0.20,  0.01,   1e-6,   150_000, 0.21),
    ("rs8",   2,   2_000,    "C", "T",  0.10,  0.01,   1e-2,   150_000, 0.21),
]

# PLINK2 .clumps: only ID / P / SP2 are read
CLUMP_ROWS = [
    ("rs2", 1e-9, "rs1,rs3"),
    ("rs5", 1e-8, "rs4,rs6"),
    ("rs7", 1e-7, "rs8"),
]


@pytest.fixture
def qc1():
    return pl.DataFrame(QC1_ROWS, schema=QC_COLS, orient="row")


@pytest.fixture
def qc2():
    return pl.DataFrame(QC2_ROWS, schema=QC_COLS, orient="row")


@pytest.fixture
def clumps():
    return pl.DataFrame(CLUMP_ROWS, schema=["ID", "P", "SP2"], orient="row")


@pytest.fixture
def make_loci(clumps, qc1, qc2):
    # factory -> each test can override any arg
    def _make(**kwargs):
        args = dict(method="mtag", clumps=clumps, qc1=qc1, qc2=qc2)
        args.update(kwargs)
        return SnpLoci(**args)
    return _make


# ---------------------------------------------------------------- _read_clumps

def test_read_clumps_explodes_members(make_loci):
    df = make_loci()._read_clumps()
    # 3 leads + 5 members, one row per SNP
    assert df.height == 8
    assert set(df.columns) == {"clump_id", "lead_snp", "lead_p", "SNP"}
    assert sorted(df.filter(pl.col("lead_snp") == "rs2")["SNP"]) == ["rs1", "rs2", "rs3"]


def test_read_clumps_lead_only_when_no_members(make_loci):
    # SP2 "." = PLINK found no SNPs in LD with the lead
    alone = pl.DataFrame([("rs2", 1e-9, ".")], schema=["ID", "P", "SP2"], orient="row")
    df = make_loci(clumps=alone)._read_clumps()
    assert df["SNP"].to_list() == ["rs2"]


def test_read_clumps_numbers_clumps_in_file_order(make_loci):
    df = make_loci()._read_clumps()
    assert df.filter(pl.col("lead_snp") == "rs2")["clump_id"][0] == 1
    assert df.filter(pl.col("lead_snp") == "rs7")["clump_id"][0] == 3


def test_read_clumps_empty_file(make_loci):
    empty = pl.DataFrame(schema={"ID": pl.String, "P": pl.Float64, "SP2": pl.String})
    df = make_loci(clumps=empty)._read_clumps()
    assert df.height == 0


# ---------------------------------------------------------------- _clump_edges

def test_clump_edges_uses_qc_positions(make_loci):
    loci = make_loci()
    loci._read_clumps()
    edges = loci._clump_edges()
    assert edges.height == 3
    first = edges.filter(pl.col("lead_snp") == "rs2")
    assert first["CHR"][0] == 1
    assert first["clump_start"][0] == 1_000
    assert first["clump_stop"][0] == 3_000
    assert first["n_clump_snps"][0] == 3


def test_clump_edges_drops_members_missing_from_qc(make_loci, qc1):
    # rs3 not in trait 1 QC -> clump 1 keeps only rs1 + rs2
    loci = make_loci(qc1=qc1.filter(pl.col("SNP") != "rs3"))
    loci._read_clumps()
    edges = loci._clump_edges()
    first = edges.filter(pl.col("lead_snp") == "rs2")
    assert first["clump_stop"][0] == 2_000
    assert first["n_clump_snps"][0] == 2


# --------------------------------------------------------------- _merge_clumps

def test_merge_clumps_keeps_distant_clumps_apart(make_loci):
    loci = make_loci()
    loci._read_clumps()
    loci._clump_edges()
    blocks = loci._merge_clumps()
    # chr1 clumps are 497 kb apart (> 250 kb), chr2 is its own
    assert blocks.height == 3
    assert blocks["block_id"].to_list() == ["1", "2", "3"]
    assert blocks["CHR"].to_list() == [1, 1, 2]


def test_merge_clumps_merges_when_merge_kb_is_large(make_loci):
    loci = make_loci(merge_kb=1_000)  # 1 Mb
    loci._read_clumps()
    loci._clump_edges()
    blocks = loci._merge_clumps()
    # both chr1 clumps -> one locus, chr2 still separate
    assert blocks.height == 2
    first = blocks.filter(pl.col("CHR") == 1)
    assert first["block_start"][0] == 1_000
    assert first["block_stop"][0] == 502_000
    assert first["n_clumps"][0] == 2
    assert first["n_clump_snps"][0] == 6


def test_merge_clumps_keeps_strongest_lead(make_loci):
    loci = make_loci(merge_kb=1_000)
    loci._read_clumps()
    loci._clump_edges()
    blocks = loci._merge_clumps()
    first = blocks.filter(pl.col("CHR") == 1)
    assert first["method_lead_snp"][0] == "rs2"   # 1e-9 beats clump 2's 1e-8
    assert first["method_lead_p"][0] == 1e-9


def test_merge_clumps_chromosome_restart_and_nesting(make_loci):
    # synthetic edges: chr2 starts LOWER than chr1 ended, and c5 sits inside c4
    edges = pl.DataFrame(
        {
            "clump_id":     [1, 2, 3, 4, 5, 6],
            "lead_snp":     ["c1", "c2", "c3", "c4", "c5", "c6"],
            "lead_p":       [1e-8, 1e-9, 1e-7, 1e-10, 1e-6, 1e-8],
            "CHR":          [1, 1, 1, 1, 1, 2],
            "clump_start":  [1_000, 252_000, 503_001, 503_500, 600_000, 5_000],
            "clump_stop":   [2_000, 253_000, 504_000, 900_000, 610_000, 6_000],
            "n_clump_snps": [10, 10, 10, 10, 10, 10],
        }
    )
    loci = make_loci()
    loci.clumps = edges
    blocks = loci._merge_clumps()

    got = list(zip(blocks["CHR"], blocks["block_start"], blocks["block_stop"]))
    assert got == [
        (1, 1_000, 253_000),     # exactly 250 kb apart -> merged
        (1, 503_001, 900_000),   # c5 nested inside c4 -> swallowed
        (2, 5_000, 6_000),       # new chromosome -> new locus
    ]


def test_merge_clumps_splits_one_bp_over_the_gap(make_loci):
    edges = pl.DataFrame(
        {
            "clump_id":     [1, 2],
            "lead_snp":     ["c1", "c2"],
            "lead_p":       [1e-8, 1e-9],
            "CHR":          [1, 1],
            "clump_start":  [1_000, 252_001],   # 250 kb + 1 bp after c1's stop
            "clump_stop":   [2_000, 253_000],
            "n_clump_snps": [10, 10],
        }
    )
    loci = make_loci()
    loci.clumps = edges
    assert loci._merge_clumps().height == 2


# ------------------------------------------------------------- _map_to_sumstats

def test_map_to_sumstats_keeps_only_shared_snps(make_loci):
    loci = make_loci()
    loci._read_clumps()
    loci._clump_edges()
    loci._merge_clumps()
    loci._map_to_sumstats()
    # rs9 is in trait 1 only, and outside the clumps anyway
    assert "rs9" not in loci.shared["SNP"].to_list()
    assert loci.locus1.height == loci.locus2.height == loci.shared.height
    assert loci.clumps["n_shared"].to_list() == [3, 3, 2]  # rs8 still in, dropped by _align_shared


def test_map_to_sumstats_suffixes_both_traits(make_loci):
    loci = make_loci()
    loci._read_clumps()
    loci._clump_edges()
    loci._merge_clumps()
    loci._map_to_sumstats()
    for col in ["BETA_1", "P_1", "FRQ_1", "BETA_2", "P_2", "FRQ_2", "A1_1", "A1_2"]:
        assert col in loci.shared.columns


# ---------------------------------------------------------------- _align_shared

def test_align_shared_flips_swapped_trait2(make_loci):
    loci = make_loci()
    loci._read_clumps()
    loci._clump_edges()
    loci._merge_clumps()
    loci._map_to_sumstats()
    loci._align_shared()

    rs3 = loci.shared.filter(pl.col("SNP") == "rs3")
    assert rs3["A1"][0] == "A"                      # trait 1's alleles kept
    assert rs3["BETA_2"][0] == pytest.approx(0.06)  # -0.06 flipped
    assert rs3["FRQ_2"][0] == pytest.approx(0.31)   # 1 - 0.69
    assert "A1_2" not in loci.shared.columns


def test_align_shared_drops_allele_mismatches(make_loci):
    loci = make_loci()
    loci._read_clumps()
    loci._clump_edges()
    loci._merge_clumps()
    loci._map_to_sumstats()
    loci._align_shared()
    # rs8 (A/G vs C/T) is gone, so the chr2 locus keeps only rs7
    assert "rs8" not in loci.shared["SNP"].to_list()
    assert loci.clumps.filter(pl.col("CHR") == 2)["n_shared"][0] == 1


def test_align_shared_keeps_per_trait_files_in_step(make_loci):
    loci = make_loci()
    loci._read_clumps()
    loci._clump_edges()
    loci._merge_clumps()
    loci._map_to_sumstats()
    loci._align_shared()
    assert loci.locus1.height == loci.locus2.height == loci.shared.height


# ------------------------------------------------------------------ _pick_leads

def test_pick_leads_per_trait_and_shared(make_loci):
    loci = make_loci()
    loci._read_clumps()
    loci._clump_edges()
    loci._merge_clumps()
    loci._map_to_sumstats()
    loci._align_shared()
    loci._pick_leads()

    first = loci.clumps.filter(pl.col("block_id") == "1")
    assert first["lead_snp_1"][0] == "rs2"          # lowest P_1 (1e-9)
    assert first["lead_snp_2"][0] == "rs2"          # lowest P_2 (1e-7)
    assert first["lead_snp_shared"][0] == "rs2"     # lowest max(P_1, P_2)


# ---------------------------------------------------------------- _set_direction

def test_set_direction_concordant_and_discordant(make_loci):
    loci = make_loci()
    out = loci.run()
    # locus 1: both betas positive -> concordant
    # locus 2: trait 1 negative, trait 2 positive -> discordant
    assert out.filter(pl.col("block_id") == "1")["direction"][0] == "concordant"
    assert out.filter(pl.col("block_id") == "2")["direction"][0] == "discordant"


# ------------------------------------------------------------ _standardise_shape

def test_standardise_shape_columns_and_order(make_loci):
    out = make_loci().run()
    assert out.columns == [
        "locus_id", "method", "block_id",
        "CHR", "start", "end", "n_shared",
        "block_start", "block_stop", "n_clumps", "n_clump_snps",
        "method_lead_snp", "method_lead_p", "direction",
        "lead_snp_1", "lead_p_1",
        "lead_snp_2", "lead_p_2",
        "lead_snp_shared", "lead_p_shared",
    ]
    assert out["locus_id"].to_list() == ["mtag:1", "mtag:2", "mtag:3"]
    assert out.equals(out.sort("CHR", "start"))


def test_run_sorts_the_snp_files(make_loci):
    loci = make_loci()
    loci.run()
    assert loci.locus1.equals(loci.locus1.sort("CHR", "BP"))
    assert loci.locus2.equals(loci.locus2.sort("CHR", "BP"))
    assert loci.shared.equals(loci.shared.sort("CHR", "BP"))


def test_run_on_empty_clumps(make_loci):
    empty = pl.DataFrame(schema={"ID": pl.String, "P": pl.Float64, "SP2": pl.String})
    out = make_loci(clumps=empty).run()
    assert out.height == 0
