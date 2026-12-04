"""End-to-end tests of met_variant_alleles against synthetic BAMs with known answers."""
from __future__ import annotations

import polars as pl
import pytest
from Bio.Seq import Seq

from conftest import (
    MINUS_CDS,
    PLUS_CDS,
    REF,
    alternating,
    del_read,
    ins_read,
    ref_read,
    snv_read,
    write_vcf,
)
from variant_funcs import met_variant_alleles

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def run(bam, ref_paths, **kw) -> pl.DataFrame:
    fasta, gff = ref_paths
    return met_variant_alleles(bam_path=bam, fasta_path=fasta, gff_path=gff, **kw)


def rows(df: pl.DataFrame, pos: int, var_type: str, contig: str = "c1") -> pl.DataFrame:
    return df.filter(
        (pl.col("contig") == contig) & (pl.col("pos") == pos) & (pl.col("var_type") == var_type)
    )


def other_base(b: str) -> str:
    return {"A": "C", "C": "G", "G": "T", "T": "A"}[b]


def test_reference_only_reads(ref_paths, make_bam):
    bam = make_bam(alternating(10, ref_read, "c1", 0, 300))
    df = run(bam, ref_paths)
    c1 = df.filter(pl.col("contig") == "c1")
    assert c1.height == 300
    assert set(c1["var_type"].unique()) == {"REF"}
    assert c1["depth"].to_list() == [10] * 300
    assert c1["AF"].to_list() == [1.0] * 300
    assert c1["ref_seq"].str.join("").item() == REF["c1"]


def test_snv_counts_af_and_strand(ref_paths, make_bam):
    pos = 10  # intergenic
    alt = other_base(REF["c1"][pos - 1])
    reads = alternating(6, ref_read, "c1", 0, 100) + alternating(4, snv_read, "c1", 0, 100, pos, alt)
    df = run(make_bam(reads), ref_paths)

    ref_row = rows(df, pos, "REF").row(0, named=True)
    assert ref_row["depth"] == 10
    assert ref_row["allele_count"] == 6
    assert ref_row["AF"] == pytest.approx(0.6)

    snv = rows(df, pos, "SNV")
    assert snv.height == 1
    s = snv.row(0, named=True)
    assert s["alt_seq"] == alt
    assert s["allele_count"] == 4
    assert s["AF"] == pytest.approx(0.4)
    assert (s["alt_fwd"], s["alt_rev"], s["ref_fwd"], s["ref_rev"]) == (2, 2, 3, 3)
    assert s["strand_bias_p"] == pytest.approx(1.0)
    assert s["is_coding"] is False


def _expected_snv_annotation(cds: str, idx: int, alt_coding: str):
    codon_start = (idx // 3) * 3
    codon_ref = cds[codon_start : codon_start + 3]
    codon_alt = list(codon_ref)
    codon_alt[idx % 3] = alt_coding
    codon_alt = "".join(codon_alt)
    return codon_ref, codon_alt, str(Seq(codon_ref).translate()), str(Seq(codon_alt).translate()), idx // 3 + 1, idx % 3 + 1


def test_snv_plus_strand_annotation(ref_paths, make_bam):
    pos = 50  # plus1 CDS starts at 31
    alt = other_base(REF["c1"][pos - 1])
    reads = alternating(5, ref_read, "c1", 0, 100) + alternating(5, snv_read, "c1", 0, 100, pos, alt)
    s = rows(run(make_bam(reads), ref_paths), pos, "SNV").row(0, named=True)

    codon_ref, codon_alt, aa_ref, aa_alt, ci, cp = _expected_snv_annotation(PLUS_CDS, pos - 31, alt)
    assert s["is_coding"] is True
    assert (s["gene"], s["transcript_id"], s["strand"]) == ("plusA", "plus1", "+")
    assert (s["codon_ref"], s["codon_alt"], s["aa_ref"], s["aa_alt"]) == (codon_ref, codon_alt, aa_ref, aa_alt)
    assert (s["codon_index"], s["codon_pos"]) == (ci, cp)


@pytest.mark.parametrize("pos", [215, 160])  # one in each segment of the minus-strand CDS
def test_snv_minus_strand_annotation(ref_paths, make_bam, pos):
    alt = other_base(REF["c1"][pos - 1])
    reads = alternating(5, ref_read, "c1", 140, 110) + alternating(5, snv_read, "c1", 140, 110, pos, alt)
    s = rows(run(make_bam(reads), ref_paths), pos, "SNV").row(0, named=True)

    # Transcript order: segment 211..240 (reversed) first, then 151..180 (reversed).
    idx = (240 - pos) if pos >= 211 else 30 + (180 - pos)
    codon_ref, codon_alt, aa_ref, aa_alt, ci, cp = _expected_snv_annotation(MINUS_CDS, idx, COMP[alt])
    assert (s["transcript_id"], s["strand"]) == ("minus1", "-")
    assert (s["codon_ref"], s["codon_alt"], s["aa_ref"], s["aa_alt"]) == (codon_ref, codon_alt, aa_ref, aa_alt)
    assert (s["codon_index"], s["codon_pos"]) == (ci, cp)


def test_deletion(ref_paths, make_bam):
    anchor = 60  # in plus1 CDS
    reads = alternating(6, ref_read, "c1", 0, 120) + alternating(4, del_read, "c1", 0, 118, anchor, 2)
    df = run(make_bam(reads), ref_paths)
    d = rows(df, anchor, "DEL")
    assert d.height == 1
    d = d.row(0, named=True)
    assert d["ref_seq"] == REF["c1"][anchor - 1 : anchor + 2]
    assert d["alt_seq"] == REF["c1"][anchor - 1]
    assert d["allele_count"] == 4
    assert d["AF"] == pytest.approx(0.4)
    assert d["effect"] == "frameshift"


def test_min_depth_and_map_qual(ref_paths, make_bam):
    reads = (
        alternating(4, ref_read, "c1", 0, 50)
        + alternating(4, ref_read, "c1", 0, 50, mapq=5)
        + alternating(6, ref_read, "c1", 100, 50)  # keeps the output non-empty
    )
    bam = make_bam(reads)
    assert rows(run(bam, ref_paths), 25, "REF")["depth"].item() == 8
    assert rows(run(bam, ref_paths, min_map_qual=10), 25, "REF")["depth"].item() == 4
    assert rows(run(bam, ref_paths, min_map_qual=10, min_depth=5), 25, "REF").height == 0


def test_vcf_filter_status(ref_paths, make_bam, tmp_path):
    pos_pass, pos_low = 10, 20
    alt_pass = other_base(REF["c1"][pos_pass - 1])
    alt_low = other_base(REF["c1"][pos_low - 1])
    reads = (
        alternating(4, ref_read, "c1", 0, 100)
        + alternating(4, snv_read, "c1", 0, 100, pos_pass, alt_pass)
        + alternating(4, snv_read, "c1", 0, 100, pos_low, alt_low)
    )
    vcf = write_vcf(
        tmp_path / "calls.vcf",
        [("c1", pos_pass, REF["c1"][pos_pass - 1], alt_pass, "PASS"),
         ("c1", pos_low, REF["c1"][pos_low - 1], alt_low, "LowQual")],
    )
    df = run(make_bam(reads), ref_paths, vcf_path=str(vcf))
    assert rows(df, pos_pass, "SNV")["VCF_PASS"].item() == "PASS"
    assert rows(df, pos_low, "SNV")["VCF_PASS"].item() == "LowQual"
    assert rows(df, 30, "REF")["VCF_PASS"].item() is None


def test_threads_match_serial(ref_paths, make_bam):
    pos = 50
    alt = other_base(REF["c1"][pos - 1])
    reads = (
        alternating(5, ref_read, "c1", 0, 300)
        + alternating(3, snv_read, "c1", 0, 300, pos, alt)
        + alternating(5, ref_read, "c2", 0, 200)
    )
    bam = make_bam(reads)
    serial = run(bam, ref_paths, threads=1)
    parallel = run(bam, ref_paths, threads=2)
    assert serial.equals(parallel)
    assert set(serial["contig"].unique()) == {"c1", "c2"}


@pytest.mark.parametrize("eqx", [False, True], ids=["M", "=X"])
def test_insertion(ref_paths, make_bam, eqx):
    anchor = 60  # in plus1 CDS
    reads = alternating(6, ref_read, "c1", 0, 120) + alternating(
        4, ins_read, "c1", 0, 120, anchor, "TTT", eqx=eqx
    )
    df = run(make_bam(reads), ref_paths)
    ins = rows(df, anchor, "INS")
    assert ins.height == 1
    i = ins.row(0, named=True)
    assert i["ref_seq"] == REF["c1"][anchor - 1]
    assert i["alt_seq"] == REF["c1"][anchor - 1] + "TTT"
    assert i["allele_count"] == 4
    assert i["AF"] == pytest.approx(0.4)
    assert (i["alt_fwd"], i["alt_rev"]) == (2, 2)
    assert i["allele_avgq"] == pytest.approx(40.0)
    assert i["effect"] == "inframe_insertion"
    # The anchor base itself is still counted as reference in every read.
    assert rows(df, anchor, "REF")["depth"].item() == 10


def test_insertion_frameshift_and_vcf_match(ref_paths, make_bam, tmp_path):
    anchor = 70
    anchor_base = REF["c1"][anchor - 1]
    reads = alternating(4, ref_read, "c1", 0, 120) + alternating(4, ins_read, "c1", 0, 120, anchor, "GA")
    vcf = write_vcf(tmp_path / "ins.vcf", [("c1", anchor, anchor_base, anchor_base + "GA", "PASS")])
    df = run(make_bam(reads), ref_paths, vcf_path=str(vcf))
    i = rows(df, anchor, "INS").row(0, named=True)
    assert i["effect"] == "frameshift"
    assert i["VCF_PASS"] == "PASS"


def test_depth_not_capped_at_pysam_default(ref_paths, make_bam):
    n = 8500  # pysam's pileup default max_depth is 8000
    df = run(make_bam([ref_read("c2", 0, 20) for _ in range(n)]), ref_paths)
    assert rows(df, 10, "REF", contig="c2")["depth"].item() == n


def test_max_depth_option(ref_paths, make_bam):
    df = run(make_bam([ref_read("c2", 0, 20) for _ in range(50)]), ref_paths, max_depth=20)
    assert rows(df, 10, "REF", contig="c2")["depth"].item() == 20


def test_missing_vcf_raises(ref_paths, make_bam, tmp_path):
    bam = make_bam(alternating(4, ref_read, "c1", 0, 50))
    with pytest.raises(FileNotFoundError):
        run(bam, ref_paths, vcf_path=str(tmp_path / "does_not_exist.vcf"))


def test_malformed_vcf_raises(ref_paths, make_bam, tmp_path):
    bam = make_bam(alternating(4, ref_read, "c1", 0, 50))
    bad = tmp_path / "bad.vcf"
    bad.write_text("this is not a vcf\n")
    with pytest.raises(ValueError, match="VCF"):
        run(bam, ref_paths, vcf_path=str(bad))
