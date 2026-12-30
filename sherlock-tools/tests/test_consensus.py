import polars as pl

from sherlock_tools.loci.consensus import ConsensusLoci

import pytest


# python3.12 -m pytest -q tests/test_consensus.py
#
# toy pair, 3 methods: lava (region), conjfdr + pleio (SNP)
#
# chr1 locus A  1,000 - 900,000      lava block holding 2 peaks
#       peak 1  100,000 - 150,000    conjfdr + pleio, IDENTICAL edges -> merged, both credited
#       peak 2  500,000 - 560,000    pleio only
# chr1 locus B  2,000,000 - 2,500,000  lava only, nothing to narrow
# chr2 locus C  1,000 - 8,000        conjfdr + pleio overlapping, no region method
#                                    their merge == the locus -> deduped into the locus window
#
# rs16 -> trait 1 only (dropped: not shared)
# rs3  -> alleles swapped in trait 2 (flipped, which turns peak 1 concordant)
# rs13 -> alleles don't match in either order (dropped)
# rs15 -> outside every locus (must never appear)

QC_COLS = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N", "FRQ"]

QC1_ROWS = [
    # SNP     CHR  BP          A1   A2   BETA    SE     P      N        FRQ
    ("rs1",   1,   50_000,     "A", "G",  0.10,  0.01,  1e-3,  100_000, 0.30),
    ("rs2",   1,   100_000,    "A", "G",  0.20,  0.01,  1e-6,  100_000, 0.30),
    ("rs16",  1,   120_000,    "A", "G",  0.11,  0.01,  1e-4,  100_000, 0.30),
    ("rs3",   1,   125_000,    "A", "G",  0.30,  0.01,  1e-9,  100_000, 0.30),
    ("rs4",   1,   150_000,    "A", "G",  0.15,  0.01,  1e-5,  100_000, 0.30),
    ("rs5",   1,   300_000,    "A", "G",  0.05,  0.01,  1e-2,  100_000, 0.30),
    ("rs6",   1,   500_000,    "C", "T", -0.20,  0.01,  1e-7,  100_000, 0.40),
    ("rs7",   1,   560_000,    "C", "T", -0.10,  0.01,  1e-4,  100_000, 0.40),
    ("rs8",   1,   900_000,    "C", "T",  0.05,  0.01,  1e-2,  100_000, 0.40),
    ("rs9",   1,   2_100_000,  "A", "G",  0.12,  0.01,  1e-5,  100_000, 0.25),
    ("rs10",  1,   2_400_000,  "A", "G",  0.08,  0.01,  1e-3,  100_000, 0.25),
    ("rs11",  2,   1_000,      "A", "G",  0.10,  0.01,  1e-5,  100_000, 0.20),
    ("rs12",  2,   3_000,      "A", "G",  0.25,  0.01,  1e-8,  100_000, 0.20),
    ("rs13",  2,   5_000,      "A", "G",  0.10,  0.01,  1e-4,  100_000, 0.20),
    ("rs14",  2,   8_000,      "A", "G",  0.07,  0.01,  1e-3,  100_000, 0.20),
    ("rs15",  2,   20_000,     "A", "G",  0.30,  0.01,  1e-9,  100_000, 0.20),
]

QC2_ROWS = [
    # same SNPs except rs16; rs3 swapped; rs13 matches in neither order
    ("rs1",   1,   50_000,     "A", "G",  0.05,  0.01,  1e-2,  150_000, 0.31),
    ("rs2",   1,   100_000,    "A", "G",  0.08,  0.01,  1e-4,  150_000, 0.31),
    ("rs3",   1,   125_000,    "G", "A", -0.09,  0.01,  1e-7,  150_000, 0.69),
    ("rs4",   1,   150_000,    "A", "G",  0.06,  0.01,  1e-3,  150_000, 0.31),
    ("rs5",   1,   300_000,    "A", "G",  0.02,  0.01,  1e-1,  150_000, 0.31),
    ("rs6",   1,   500_000,    "C", "T",  0.10,  0.01,  1e-5,  150_000, 0.41),
    ("rs7",   1,   560_000,    "C", "T",  0.05,  0.01,  1e-2,  150_000, 0.41),
    ("rs8",   1,   900_000,    "C", "T",  0.01,  0.01,  5e-1,  150_000, 0.41),
    ("rs9",   1,   2_100_000,  "A", "G",  0.04,  0.01,  1e-2,  150_000, 0.26),
    ("rs10",  1,   2_400_000,  "A", "G",  0.09,  0.01,  1e-6,  150_000, 0.26),
    ("rs11",  2,   1_000,      "A", "G",  0.05,  0.01,  1e-3,  150_000, 0.21),
    ("rs12",  2,   3_000,      "A", "G",  0.12,  0.01,  1e-6,  150_000, 0.21),
    ("rs13",  2,   5_000,      "C", "T",  0.05,  0.01,  1e-2,  150_000, 0.21),
    ("rs14",  2,   8_000,      "A", "G",  0.03,  0.01,  1e-2,  150_000, 0.21),
    ("rs15",  2,   20_000,     "A", "G",  0.20,  0.01,  1e-7,  150_000, 0.21),
]

# only these columns are read from a method's .loci.tsv
LOCI_COLS = ["locus_id", "method", "CHR", "start", "end", "direction"]

LAVA_ROWS = [
    ("lava:1",     "lava",     1,  1_000,      900_000,    "concordant"),
    ("lava:2",     "lava",     1,  2_000_000,  2_500_000,  "concordant"),
]

CONJFDR_ROWS = [
    ("conjfdr:1",  "conjfdr",  1,  100_000,    150_000,    "concordant"),
    ("conjfdr:2",  "conjfdr",  2,  1_000,      5_000,      "concordant"),
]

PLEIO_ROWS = [
    ("pleio:1",    "pleio",    1,  100_000,    150_000,    "concordant"),
    ("pleio:2",    "pleio",    1,  500_000,    560_000,    "discordant"),
    ("pleio:3",    "pleio",    2,  3_000,      8_000,      "concordant"),
]


@pytest.fixture
def qc1():
    return pl.DataFrame(QC1_ROWS, schema=QC_COLS, orient="row")


@pytest.fixture
def qc2():
    return pl.DataFrame(QC2_ROWS, schema=QC_COLS, orient="row")


@pytest.fixture
def loci_in():
    return {
        "lava":    pl.DataFrame(LAVA_ROWS, schema=LOCI_COLS, orient="row"),
        "conjfdr": pl.DataFrame(CONJFDR_ROWS, schema=LOCI_COLS, orient="row"),
        "pleio":   pl.DataFrame(PLEIO_ROWS, schema=LOCI_COLS, orient="row"),
    }


@pytest.fixture
def make_loci(loci_in, qc1, qc2):
    # factory -> each test can override any arg
    def _make(**kwargs):
        args = dict(loci=loci_in, qc1=qc1, qc2=qc2)
        args.update(kwargs)
        return ConsensusLoci(**args)
    return _make


@pytest.fixture
def ran(make_loci):
    # full run, for the tests that only look at the end state
    loci = make_loci()
    loci.run()
    return loci


def window(loci, window_id):
    return loci.windows.filter(pl.col("window_id") == window_id).to_dicts()[0]


# ------------------------------------------------------------------ _read_loci

def test_read_loci_stacks_every_method(make_loci):
    df = make_loci()._read_loci()
    assert df.height == 7
    assert set(df.columns) == {
        "method_locus_id", "method", "CHR", "start", "end", "method_direction", "is_snp"
    }


def test_read_loci_flags_snp_methods(make_loci):
    df = make_loci()._read_loci()
    flags = dict(zip(df["method"], df["is_snp"]))
    assert flags["lava"] is False
    assert flags["conjfdr"] is True
    assert flags["pleio"] is True


def test_read_loci_snp_methods_argument_is_used(make_loci):
    # pleio demoted to a region method
    df = make_loci(snp_methods=("conjfdr",))._read_loci()
    flags = dict(zip(df["method"], df["is_snp"]))
    assert flags["pleio"] is False


# ----------------------------------------------------------------- _merge_loci

def test_merge_loci_merges_overlapping_methods(make_loci):
    loci = make_loci()
    loci._read_loci()
    df = loci._merge_loci()
    assert df.height == 3
    assert df["locus_id"].to_list() == [
        "chr1_1000_900000",
        "chr1_2000000_2500000",
        "chr2_1000_8000",
    ]


def test_merge_loci_counts_and_credits_its_inputs(make_loci):
    loci = make_loci()
    loci._read_loci()
    df = loci._merge_loci()
    row = df.filter(pl.col("locus_id") == "chr1_1000_900000").to_dicts()[0]
    assert row["n_input_loci"] == 4
    assert row["methods"] == ["conjfdr", "lava", "pleio"]


def test_merge_loci_gap_joins_neighbours(make_loci):
    # 900 kb -> 2.0 Mb is a 1.1 Mb gap: merge_kb 2000 closes it
    loci = make_loci(merge_kb=2000)
    loci._read_loci()
    df = loci._merge_loci()
    assert df.height == 2
    assert df["locus_id"][0] == "chr1_1000_2500000"


# ----------------------------------------------------------------- _find_peaks

def test_find_peaks_numbers_peaks_inside_a_locus(make_loci):
    loci = make_loci()
    loci._read_loci()
    loci._merge_loci()
    df = loci._find_peaks()
    peaks = dict(zip(df["method_locus_id"], df["peak"]))
    assert peaks["conjfdr:1"] == 1
    assert peaks["pleio:1"] == 1     # identical edges -> same peak
    assert peaks["pleio:2"] == 2     # 350 kb away -> its own peak


def test_find_peaks_restarts_in_each_locus(make_loci):
    loci = make_loci()
    loci._read_loci()
    loci._merge_loci()
    df = loci._find_peaks()
    peaks = dict(zip(df["method_locus_id"], df["peak"]))
    # chr2 is a different locus, so its first peak is 1 again
    assert peaks["conjfdr:2"] == 1
    assert peaks["pleio:3"] == 1


def test_find_peaks_leaves_region_methods_null(make_loci):
    loci = make_loci()
    loci._read_loci()
    loci._merge_loci()
    df = loci._find_peaks()
    region = df.filter(pl.col("method") == "lava")
    assert region["peak"].null_count() == region.height


def test_find_peaks_without_snp_methods(make_loci):
    loci = make_loci(snp_methods=())
    loci._read_loci()
    loci._merge_loci()
    df = loci._find_peaks()
    assert df["peak"].null_count() == df.height


# ---------------------------------------------------------------- _make_windows

def test_make_windows_dedupes_identical_edges(make_loci):
    loci = make_loci()
    loci._read_loci()
    loci._merge_loci()
    loci._find_peaks()
    df = loci._make_windows()
    # 3 loci + 3 peaks + 4 method windows = 10 candidates, 7 survive
    assert df.height == 7


def test_make_windows_credits_both_methods_of_a_merged_peak(make_loci):
    loci = make_loci()
    loci._read_loci()
    loci._merge_loci()
    loci._find_peaks()
    loci._make_windows()
    row = window(loci, "chr1_100000_150000")
    assert row["methods"] == "conjfdr,pleio"
    assert row["n_methods"] == 2
    assert row["tag"] == "merged"
    assert row["folder"] == "peak1_merged"


def test_make_windows_names_a_single_method_peak_after_it(make_loci):
    loci = make_loci()
    loci._read_loci()
    loci._merge_loci()
    loci._find_peaks()
    loci._make_windows()
    row = window(loci, "chr1_500000_560000")
    assert row["tag"] == "pleio"
    assert row["folder"] == "peak2_pleio"


def test_make_windows_locus_window_wins_the_dedupe(make_loci):
    # on chr2 the merged peak has the same edges as the locus
    loci = make_loci()
    loci._read_loci()
    loci._merge_loci()
    loci._find_peaks()
    loci._make_windows()
    row = window(loci, "chr2_1000_8000")
    assert row["peak"] == 0
    assert row["source"] == "locus"
    assert row["folder"] == "locus"
    assert row["methods"] == "conjfdr,pleio"


def test_make_windows_keeps_each_methods_own_edges(make_loci):
    loci = make_loci()
    loci._read_loci()
    loci._merge_loci()
    loci._find_peaks()
    loci._make_windows()
    folders = loci.windows.filter(pl.col("locus_id") == "chr2_1000_8000")["folder"].to_list()
    assert sorted(folders) == ["locus", "peak1_conjfdr", "peak1_pleio"]


def test_make_windows_reports_width_in_kb(make_loci):
    loci = make_loci()
    loci._read_loci()
    loci._merge_loci()
    loci._find_peaks()
    loci._make_windows()
    assert window(loci, "chr1_100000_150000")["kb"] == 50.0


# ------------------------------------------------------------- _map_to_sumstats

def test_map_to_sumstats_counts_shared_snps_per_window(ran):
    counts = dict(zip(ran.windows["window_id"], ran.windows["n_shared"]))
    assert counts["chr1_1000_900000"] == 8       # rs1-rs8, rs16 is trait 1 only
    assert counts["chr1_100000_150000"] == 3     # rs2, rs3, rs4
    assert counts["chr1_500000_560000"] == 2     # rs6, rs7
    assert counts["chr2_1000_8000"] == 3         # rs11, rs12, rs14 (rs13 dropped)


def test_map_to_sumstats_puts_a_snp_in_every_window_holding_it(ran):
    windows = ran.shared.filter(pl.col("SNP") == "rs3")["window_id"].to_list()
    assert sorted(windows) == ["chr1_100000_150000", "chr1_1000_900000"]


def test_map_to_sumstats_ignores_snps_outside_every_locus(ran):
    assert ran.shared.filter(pl.col("SNP") == "rs15").height == 0


def test_map_to_sumstats_drops_snps_missing_from_trait_2(ran):
    assert ran.shared.filter(pl.col("SNP") == "rs16").height == 0


# ----------------------------------------------------------------- _align_shared

def test_align_shared_flips_swapped_alleles(ran):
    row = ran.shared.filter(
        (pl.col("SNP") == "rs3") & (pl.col("window_id") == "chr1_100000_150000")
    ).to_dicts()[0]
    assert row["A1"] == "A" and row["A2"] == "G"
    assert row["BETA_2"] == pytest.approx(0.09)
    assert row["FRQ_2"] == pytest.approx(0.31)


def test_align_shared_drops_allele_mismatches(ran):
    assert ran.shared.filter(pl.col("SNP") == "rs13").height == 0


def test_align_shared_keeps_both_traits_on_the_same_snps(ran):
    keys = ["SNP", "window_id"]
    assert ran.locus1.select(keys).sort(keys).equals(ran.locus2.select(keys).sort(keys))
    assert ran.locus1.select(keys).sort(keys).equals(ran.shared.select(keys).sort(keys))


# ------------------------------------------------------------------- _pick_leads

def test_pick_leads_picks_each_traits_own_best_snp(ran):
    row = window(ran, "chr1_1000_900000")
    assert row["lead_snp_1"] == "rs3" and row["lead_p_1"] == pytest.approx(1e-9)
    assert row["lead_snp_2"] == "rs3" and row["lead_p_2"] == pytest.approx(1e-7)


def test_pick_leads_shared_lead_is_the_lowest_worse_p(ran):
    # rs6 max(1e-7, 1e-5) = 1e-5 beats rs7 max(1e-4, 1e-2) = 1e-2
    row = window(ran, "chr1_500000_560000")
    assert row["lead_snp_shared"] == "rs6"
    assert row["lead_p_shared"] == pytest.approx(1e-5)


# ----------------------------------------------------------------- _set_direction

def test_set_direction_uses_the_aligned_betas(ran):
    # rs3 is swapped in trait 2: unflipped it would look discordant
    assert window(ran, "chr1_100000_150000")["direction"] == "concordant"


def test_set_direction_marks_opposite_effects(ran):
    # rs6: trait 1 -0.20, trait 2 +0.10
    assert window(ran, "chr1_500000_560000")["direction"] == "discordant"


# ------------------------------------------------------------- _standardise_shape

def test_standardise_shape_window_columns(ran):
    assert ran.windows.columns == [
        "window_id", "locus_id", "folder",
        "CHR", "start", "end", "kb",
        "peak", "tag", "source",
        "methods", "n_methods", "n_shared",
        "direction",
        "lead_snp_1", "lead_p_1",
        "lead_snp_2", "lead_p_2",
        "lead_snp_shared", "lead_p_shared",
    ]


def test_standardise_shape_loci_table(ran):
    rows = {row["locus_id"]: row for row in ran.loci.to_dicts()}
    assert rows["chr1_1000_900000"]["n_peaks"] == 2
    assert rows["chr1_1000_900000"]["n_windows"] == 3
    assert rows["chr1_2000000_2500000"]["n_peaks"] == 0
    assert rows["chr1_2000000_2500000"]["n_windows"] == 1
    assert rows["chr2_1000_8000"]["n_peaks"] == 1
    assert rows["chr2_1000_8000"]["n_windows"] == 3


def test_standardise_shape_members_map_back_to_their_locus(ran):
    rows = {row["method_locus_id"]: row for row in ran.members.to_dicts()}
    assert rows["lava:1"]["locus_id"] == "chr1_1000_900000"
    assert rows["pleio:2"]["locus_id"] == "chr1_1000_900000"
    assert rows["pleio:2"]["peak"] == 2
    assert rows["lava:1"]["peak"] is None


def test_standardise_shape_sorts_by_position(ran):
    assert ran.windows.sort("CHR", "start", "peak").equals(ran.windows)
    assert ran.locus1.sort("CHR", "BP").equals(ran.locus1)


# -------------------------------------------------------------------------- run

def test_run_end_to_end(ran):
    assert ran.loci.height == 3
    assert ran.windows.height == 7
    assert ran.shared.height == 22
    assert ran.windows["n_shared"].sum() == ran.shared.height


def test_run_without_snp_methods_keeps_every_locus_whole(make_loci):
    loci = make_loci(snp_methods=())
    loci.run()
    assert loci.windows.height == loci.loci.height == 3
    assert loci.windows["folder"].unique().to_list() == ["locus"]
    assert loci.loci["n_peaks"].sum() == 0


def test_run_with_one_method_only(make_loci, loci_in):
    loci = make_loci(loci={"pleio": loci_in["pleio"]})
    loci.run()
    # 2 loci on chr1 (100-150 kb, 500-560 kb) + 1 on chr2, each one window
    assert loci.loci.height == 3
    assert loci.windows.height == 3
    assert loci.windows["tag"].unique().to_list() == ["locus"]


# ------------------------------- two methods sharing edges inside a peak (real AD_SCZ chr17 case)
#
# lava    1 - 20,000     the locus
# conjfdr 1,000 - 5,000  |  same edges as mtag -> one method window backed by both
# mtag    1,000 - 5,000  |
# pleio   1,000 - 8,000  the whole peak, so the merged window has pleio's edges
#
# tagging a window "merged" because it has 2 methods put this method window and the real
# merged window in the same folder

SHARED_EDGE_LOCI = {
    "lava":    [("lava:9",    "lava",    3,      1,  20_000, "concordant")],
    "conjfdr": [("conjfdr:9", "conjfdr", 3,  1_000,   5_000, "concordant")],
    "mtag":    [("mtag:9",    "mtag",    3,  1_000,   5_000, "concordant")],
    "pleio":   [("pleio:9",   "pleio",   3,  1_000,   8_000, "concordant")],
}

SHARED_EDGE_QC1 = [
    ("rs21", 3,  2_000, "A", "G",  0.20, 0.01, 1e-6, 100_000, 0.30),
    ("rs22", 3,  4_000, "A", "G",  0.30, 0.01, 1e-9, 100_000, 0.30),
    ("rs23", 3,  6_000, "A", "G",  0.15, 0.01, 1e-5, 100_000, 0.30),
    ("rs24", 3, 15_000, "A", "G",  0.10, 0.01, 1e-3, 100_000, 0.30),
]

SHARED_EDGE_QC2 = [
    ("rs21", 3,  2_000, "A", "G",  0.08, 0.01, 1e-4, 150_000, 0.31),
    ("rs22", 3,  4_000, "A", "G",  0.09, 0.01, 1e-7, 150_000, 0.31),
    ("rs23", 3,  6_000, "A", "G",  0.05, 0.01, 1e-3, 150_000, 0.31),
    ("rs24", 3, 15_000, "A", "G",  0.02, 0.01, 1e-1, 150_000, 0.31),
]


@pytest.fixture
def shared_edges():
    loci = {m: pl.DataFrame(rows, schema=LOCI_COLS, orient="row")
            for m, rows in SHARED_EDGE_LOCI.items()}
    out = ConsensusLoci(
        loci=loci,
        qc1=pl.DataFrame(SHARED_EDGE_QC1, schema=QC_COLS, orient="row"),
        qc2=pl.DataFrame(SHARED_EDGE_QC2, schema=QC_COLS, orient="row"),
    )
    out.run()
    return out


def test_shared_edges_make_three_windows(shared_edges):
    assert shared_edges.loci.height == 1
    assert shared_edges.windows.height == 3


def test_shared_edges_merged_window_is_the_whole_peak(shared_edges):
    row = window(shared_edges, "chr3_1000_8000")
    assert row["source"] == "merged"
    assert row["tag"] == "merged"
    assert row["folder"] == "peak1_merged"
    assert row["methods"] == "conjfdr,mtag,pleio"


def test_shared_edges_method_window_is_named_after_its_methods(shared_edges):
    # conjfdr and mtag share edges but are not the peak's merged window
    row = window(shared_edges, "chr3_1000_5000")
    assert row["source"] == "method"
    assert row["tag"] == "conjfdr_mtag"
    assert row["folder"] == "peak1_conjfdr_mtag"


def test_no_two_windows_share_a_folder(shared_edges, ran):
    for loci in (shared_edges, ran):
        folders = loci.windows.select("locus_id", "folder")
        assert folders.height == folders.unique().height


# ---------------------------------------------------- peaks counted from the member loci

def test_peaks_are_counted_even_when_the_peak_window_is_the_locus(make_loci, loci_in):
    # one SNP method only: each peak has the same edges as its locus, so every peak window
    # is deduped into the locus window and no window is left carrying peak 1
    loci = make_loci(loci={"pleio": loci_in["pleio"]})
    loci.run()
    assert loci.windows["peak"].max() == 0
    assert loci.loci["n_peaks"].to_list() == [1, 1, 1]


def test_peaks_stay_zero_without_snp_methods(make_loci, loci_in):
    loci = make_loci(loci={"lava": loci_in["lava"]})
    loci.run()
    assert loci.loci["n_peaks"].to_list() == [0, 0]
