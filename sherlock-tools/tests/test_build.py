import polars as pl

from sherlock_tools.genome.build import BuildDetector

import pytest


# python3.12 -m pytest -q tests/test_build.py
# toy reference: 20 SNPs on chr1, GRCh38 = GRCh37 + 500
# swapped in for the real parquet so tests are small + fast

REF = pl.DataFrame({
    "SNP":       [f"rs{i}" for i in range(1, 21)],
    "CHR":       ["1"] * 20,
    "BP_GRCh37": [i * 1000 for i in range(1, 21)],
    "BP_GRCh38": [i * 1000 + 500 for i in range(1, 21)],
    "A1":        ["A"] * 20,
    "A2":        ["G"] * 20,
})

def toy_sumstats(build, ids="rsid", chr_prefix=False, alleles=("A", "G")):
    # user table in one build, built from the toy reference
    pos_col = "BP_GRCh37" if build == "GRCh37" else "BP_GRCh38"
    df = REF.select(
        pl.col("SNP"),
        pl.col("CHR"),
        pl.col(pos_col).alias("POS"),
        pl.lit(alleles[0]).alias("A1"),
        pl.lit(alleles[1]).alias("A2"),
    )
    if ids == "chrpos":
        df = df.with_columns(pl.format("{}:{}", "CHR", "POS").alias("SNP"))
    if chr_prefix:
        df = df.with_columns(pl.format("chr{}", "CHR").alias("CHR"))
    return df

@pytest.fixture
def make_detector(monkeypatch):
    # factory -> each test passes its own sumstats + any arg
    def fake_load(self):
        self.reference = REF
        return REF
    monkeypatch.setattr(BuildDetector, "_load_reference", fake_load)

    def _make(sumstats, **kwargs):
        args = dict(
            sumstats=sumstats,
            snp_col="SNP",
            chr_col="CHR",
            pos_col="POS",
            a1_col="A1",
            a2_col="A2",
            min_snps=5,
        )
        args.update(kwargs)
        return BuildDetector(**args)
    return _make


# real packaged file (not the toy one)
def test_load_reference_real_file():
    bd = BuildDetector(pl.DataFrame(), snp_col="SNP", chr_col="CHR", pos_col="POS")
    ref = bd._load_reference()
    assert ref.columns == ["SNP", "CHR", "BP_GRCh37", "BP_GRCh38", "A1", "A2"]
    assert ref["CHR"].dtype == pl.String
    assert ref.height > 1_000_000

def test_match_by_rsid(make_detector):
    bd = make_detector(toy_sumstats("GRCh37"))
    bd._load_reference()
    rates = bd._match_by_rsid()
    assert rates == {"method": "rsid", "n_matched": 20, "GRCh37": 1.0, "GRCh38": 0.0}

def test_match_by_rsid_no_hits(make_detector):
    bd = make_detector(toy_sumstats("GRCh37", ids="chrpos"))
    bd._load_reference()
    rates = bd._match_by_rsid()
    assert rates["n_matched"] == 0
    assert rates["GRCh37"] is None

def test_match_by_position(make_detector):
    bd = make_detector(toy_sumstats("GRCh38", ids="chrpos"))
    bd._load_reference()
    rates = bd._match_by_position()
    assert rates == {"method": "position", "n_matched": 20, "GRCh37": 0.0, "GRCh38": 1.0}

def test_match_by_position_swapped_alleles(make_detector):
    bd = make_detector(toy_sumstats("GRCh37", ids="chrpos", alleles=("G", "A")))
    bd._load_reference()
    assert bd._match_by_position()["n_matched"] == 20

def test_match_by_position_wrong_alleles(make_detector):
    bd = make_detector(toy_sumstats("GRCh37", ids="chrpos", alleles=("C", "T")))
    bd._load_reference()
    assert bd._match_by_position()["n_matched"] == 0

def test_match_by_position_no_alleles(make_detector):
    bd = make_detector(toy_sumstats("GRCh37", ids="chrpos", alleles=("C", "T")), a1_col=None, a2_col=None)
    bd._load_reference()
    assert bd._match_by_position()["n_matched"] == 20

def test_detect_grch37(make_detector):
    bd = make_detector(toy_sumstats("GRCh37"))
    assert bd.detect() == "GRCh37"
    assert bd.build == "GRCh37"

def test_detect_grch38(make_detector):
    assert make_detector(toy_sumstats("GRCh38")).detect() == "GRCh38"

def test_detect_chrpos_fallback(make_detector):
    bd = make_detector(toy_sumstats("GRCh38", ids="chrpos", chr_prefix=True))
    assert bd.detect() == "GRCh38"
    assert bd.match_rates["method"] == "position"

def test_detect_mixed_raises(make_detector):
    mixed = pl.concat([toy_sumstats("GRCh37").head(10), toy_sumstats("GRCh38").tail(10)])
    with pytest.raises(ValueError, match="Can't detect genome build"):
        make_detector(mixed).detect()

def test_detect_too_few_raises(make_detector):
    with pytest.raises(ValueError, match="only 3 SNPs matched"):
        make_detector(toy_sumstats("GRCh37").head(3)).detect()
