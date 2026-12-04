"""Genetic code (#10), GFF phase (#11), unstranded CDS (#12), safe multiprocessing (#21)."""
from __future__ import annotations

import warnings

import polars as pl
import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from conftest import MINUS_CDS, PLUS_CDS, REF, alternating, ref_read, snv_read
from consensus_funcs import write_consensus_aa_fasta
from variant_funcs import _fisher_exact_two_sided, met_variant_alleles

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
PLUS = "c1\ttest\tCDS\t31\t120\t.\t+\t{phase}\tID=cds-plus1;Parent=plus1;gene=plusA{extra}"
MINUS_A = "c1\ttest\tCDS\t151\t180\t.\t-\t0\tID=cds-minus1a;Parent=minus1;gene=minusB"
MINUS_B = "c1\ttest\tCDS\t211\t240\t.\t-\t{phase}\tID=cds-minus1b;Parent=minus1;gene=minusB"


def run(bam, fasta, gff, **kw) -> pl.DataFrame:
    return met_variant_alleles(bam_path=bam, fasta_path=fasta, gff_path=gff, **kw)


def snv_row(df, pos):
    return df.filter((pl.col("pos") == pos) & (pl.col("var_type") == "SNV")).row(0, named=True)


def find_tga_snv():
    """A (genomic pos, alt) in plus1 whose SNV turns a codon into TGA (not a stop already)."""
    for ci in range(len(PLUS_CDS) // 3):
        codon = PLUS_CDS[ci * 3 : ci * 3 + 3]
        if codon in ("TAA", "TAG", "TGA"):
            continue
        for k in range(3):
            if all(codon[j] == "TGA"[j] for j in range(3) if j != k):
                return 31 + ci * 3 + k, "TGA"[k]
    raise AssertionError("fixture has no codon one SNV from TGA")


def aa_fasta(df, fasta, gff, tmp_path, **kw):
    out = tmp_path / "aa.fa"
    write_consensus_aa_fasta(df, fasta, gff, str(out), **kw)
    with open(out) as fh:
        return {r.id: str(r.seq) for r in SeqIO.parse(fh, "fasta")}


# ---- #10 genetic code ------------------------------------------------------------


@pytest.mark.parametrize("table, effect, aa", [(1, "nonsense", "*"), (11, "nonsense", "*"), (4, "missense", "W")])
def test_transl_table_option(ref_paths, make_bam, table, effect, aa):
    fasta, gff = ref_paths
    pos, alt = find_tga_snv()
    bam = make_bam(alternating(6, snv_read, "c1", 0, 150, pos, alt))
    s = snv_row(run(bam, fasta, gff, transl_table=table), pos)
    assert s["codon_alt"] == "TGA"
    assert (s["aa_alt"], s["effect"]) == (aa, effect)


def test_transl_table_from_gff_attribute_overrides_default(ref_paths, make_bam, make_gff):
    fasta, _ = ref_paths
    gff = make_gff([PLUS.format(phase=0, extra=";transl_table=4")])
    pos, alt = find_tga_snv()
    bam = make_bam(alternating(6, snv_read, "c1", 0, 150, pos, alt))
    assert snv_row(run(bam, fasta, gff, transl_table=11), pos)["effect"] == "missense"


def test_consensus_aa_uses_transl_table(ref_paths, make_bam, tmp_path):
    fasta, gff = ref_paths
    pos, alt = find_tga_snv()
    df = run(make_bam(alternating(6, snv_read, "c1", 0, 300, pos, alt)), fasta, gff)
    codon_index = (pos - 31) // 3
    assert aa_fasta(df, fasta, gff, tmp_path, transl_table=1)["c1|plus1"][codon_index] == "*"
    assert aa_fasta(df, fasta, gff, tmp_path, transl_table=4)["c1|plus1"][codon_index] == "W"


def test_invalid_transl_table(ref_paths, make_bam):
    fasta, gff = ref_paths
    bam = make_bam(alternating(4, ref_read, "c1", 0, 50))
    with pytest.raises(ValueError, match="translation table"):
        run(bam, fasta, gff, transl_table=99)


# ---- #11 phase -----------------------------------------------------------------


def test_phase_plus_strand(ref_paths, make_bam, make_gff):
    fasta, _ = ref_paths
    gff = make_gff([PLUS.format(phase=1, extra="")])  # first full codon starts at 32
    pos = 50
    alt = {"A": "C", "C": "G", "G": "T", "T": "A"}[REF["c1"][pos - 1]]
    reads = alternating(6, snv_read, "c1", 0, 150, pos, alt) + alternating(6, snv_read, "c1", 0, 150, 31, alt)
    df = run(make_bam(reads), fasta, gff)

    cds = PLUS_CDS[1:]
    idx = pos - 32
    codon_ref = cds[(idx // 3) * 3 : (idx // 3) * 3 + 3]
    s = snv_row(df, pos)
    assert (s["codon_ref"], s["codon_index"], s["codon_pos"]) == (codon_ref, idx // 3 + 1, idx % 3 + 1)

    # Position 31 is the partial leading codon: coding, but no codon call.
    p = snv_row(df, 31)
    assert p["is_coding"] is True
    assert (p["codon_ref"], p["codon_index"], p["effect"]) == (None, None, "partial_codon")


def test_phase_minus_strand(ref_paths, make_bam, make_gff, tmp_path):
    fasta, _ = ref_paths
    # The 5' end of a minus-strand CDS is its highest coordinate (240), so the phase
    # that matters is on the 211..240 segment.
    gff = make_gff([MINUS_A, MINUS_B.format(phase=2)])
    pos = 215
    alt = {"A": "C", "C": "G", "G": "T", "T": "A"}[REF["c1"][pos - 1]]
    df = run(make_bam(alternating(6, snv_read, "c1", 0, 300, pos, alt)), fasta, gff)

    cds = MINUS_CDS[2:]
    idx = (240 - pos) - 2
    codon_ref = cds[(idx // 3) * 3 : (idx // 3) * 3 + 3]
    s = snv_row(df, pos)
    assert (s["codon_ref"], s["codon_index"], s["codon_pos"]) == (codon_ref, idx // 3 + 1, idx % 3 + 1)

    mut = list(MINUS_CDS)
    mut[240 - pos] = COMP[alt]
    expected = str(Seq("".join(mut)[2:] + "N" * (-(len(MINUS_CDS) - 2) % 3)).translate())
    assert aa_fasta(df, fasta, gff, tmp_path)["c1|minus1"] == expected


# ---- #12 unstranded CDS ----------------------------------------------------------


@pytest.mark.parametrize("strand", [".", "?"])
def test_unstranded_cds_skipped_with_warning(ref_paths, make_bam, make_gff, capsys, strand):
    fasta, _ = ref_paths
    gff = make_gff([
        PLUS.format(phase=0, extra=""),
        f"c1\ttest\tCDS\t250\t279\t.\t{strand}\t0\tID=cds-x;Parent=x1",
    ])
    pos = 260
    alt = {"A": "C", "C": "G", "G": "T", "T": "A"}[REF["c1"][pos - 1]]
    df = run(make_bam(alternating(6, snv_read, "c1", 200, 90, pos, alt)), fasta, gff)
    s = snv_row(df, pos)
    assert s["is_coding"] is False and s["effect"] is None
    err = capsys.readouterr().err
    assert "x1" in err and "strand" in err


def test_mixed_strand_transcript_skipped(ref_paths, make_bam, make_gff, capsys):
    fasta, _ = ref_paths
    gff = make_gff([
        "c1\ttest\tCDS\t151\t180\t.\t+\t0\tParent=mixed",
        "c1\ttest\tCDS\t211\t240\t.\t-\t0\tParent=mixed",
    ])
    pos = 215
    alt = {"A": "C", "C": "G", "G": "T", "T": "A"}[REF["c1"][pos - 1]]
    df = run(make_bam(alternating(6, snv_read, "c1", 140, 110, pos, alt)), fasta, gff)
    assert snv_row(df, pos)["is_coding"] is False
    assert "mixed" in capsys.readouterr().err


# ---- #21 multiprocessing ----------------------------------------------------------


def test_threads_do_not_fork_multithreaded_process(ref_paths, make_bam, monkeypatch):
    import variant_funcs

    used = {}
    real_pool = variant_funcs.ProcessPoolExecutor

    def spy_pool(*args, **kw):
        ctx = kw.get("mp_context")
        used["start_method"] = ctx.get_start_method() if ctx else None
        return real_pool(*args, **kw)

    monkeypatch.setattr(variant_funcs, "ProcessPoolExecutor", spy_pool)
    fasta, gff = ref_paths
    reads = alternating(5, ref_read, "c1", 0, 300) + alternating(5, ref_read, "c2", 0, 200)
    bam = make_bam(reads)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        parallel = run(bam, fasta, gff, threads=2)
    assert used["start_method"] == "spawn"
    assert not [w for w in caught if issubclass(w.category, DeprecationWarning) and "fork()" in str(w.message)]
    assert not [w for w in caught if issubclass(w.category, ResourceWarning)]
    assert parallel.equals(run(bam, fasta, gff, threads=1))


# ---- strand-bias p-value rounding -------------------------------------------------


@pytest.mark.parametrize(
    "table, expected",
    [((5, 5, 5, 5), 1.0), ((3, 1, 1, 3), 0.4857142857142857), ((10, 0, 0, 10), 1.0825088224469026e-05)],
)
def test_fisher_exact(table, expected):
    p = _fisher_exact_two_sided(*table)
    assert p == pytest.approx(expected, rel=1e-9)
    if expected == 1.0:
        assert p == 1.0
