"""Consensus FASTA and consensus amino-acid FASTA."""
from __future__ import annotations

import polars as pl
import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from conftest import MINUS_CDS, PLUS_CDS, REF, alternating, ref_read, snv_read
from consensus_funcs import _get_majority_base, write_consensus_aa_fasta
from variant_funcs import met_variant_alleles

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def position(ref: str, ref_af: float, alts: dict) -> pl.DataFrame:
    rows = [dict(var_type="REF", allele_type="ref", ref_seq=ref, alt_seq=None, depth=100, AF=ref_af)]
    rows += [
        dict(var_type="SNV", allele_type="alt", ref_seq=ref, alt_seq=a, depth=100, AF=af)
        for a, af in alts.items()
    ]
    return pl.DataFrame(rows)


@pytest.mark.parametrize(
    "ref_af, alts, threshold, expected",
    [
        (0.4, {"G": 0.6}, 0.5, "G"),            # clear majority alt
        (0.97, {"G": 0.03}, 0.5, "A"),          # clear majority ref
        (0.49, {"G": 0.48, "T": 0.03}, 0.5, "R"),  # low-frequency error allele excluded
        (0.49, {"G": 0.48, "T": 0.03}, 0.98, "D"),  # strict threshold needs all three
        (0.6, {"G": 0.4}, 0.7, "R"),            # majority below threshold -> ambiguity
        (0.3, {}, 0.5, "N"),                    # most reads not A/C/G/T: cannot reach threshold
    ],
)
def test_majority_base(ref_af, alts, threshold, expected):
    assert _get_majority_base(position("A", ref_af, alts), threshold) == expected


def _consensus_aa(tmp_path, ref_paths, make_bam, reads):
    fasta, gff = ref_paths
    df = met_variant_alleles(bam_path=make_bam(reads), fasta_path=fasta, gff_path=gff)
    out = tmp_path / "aa.fasta"
    write_consensus_aa_fasta(df, fasta, gff, str(out))
    with open(out) as fh:
        return {rec.id: str(rec.seq) for rec in SeqIO.parse(fh, "fasta")}


def test_consensus_aa_matches_reference_translation(tmp_path, ref_paths, make_bam):
    aa = _consensus_aa(tmp_path, ref_paths, make_bam, alternating(6, ref_read, "c1", 0, 300))
    assert aa["c1|plus1"] == str(Seq(PLUS_CDS).translate())
    assert aa["c1|minus1"] == str(Seq(MINUS_CDS).translate())


def test_consensus_aa_minus_strand_with_variant(tmp_path, ref_paths, make_bam):
    pos = 215  # first codons of minus1 (transcript order starts at 240)
    alt = {"A": "C", "C": "G", "G": "T", "T": "A"}[REF["c1"][pos - 1]]
    aa = _consensus_aa(tmp_path, ref_paths, make_bam, alternating(6, snv_read, "c1", 0, 300, pos, alt))
    cds = list(MINUS_CDS)
    cds[240 - pos] = COMP[alt]
    assert aa["c1|minus1"] == str(Seq("".join(cds)).translate())
