"""Shared synthetic fixtures: a small reference, GFF and BAM builder with known answers.

Layout of the synthetic reference (1-based, inclusive):

  contig c1 (300 bp)
    plus1   CDS  31..120  (+)            single segment, 30 codons
    minus1  CDS 151..180, 211..240 (-)   two segments, 20 codons
  contig c2 (200 bp)  no features
"""
from __future__ import annotations

import random
from pathlib import Path
from typing import Iterable, List, NamedTuple, Optional

import pysam
import pytest
from Bio.Seq import Seq


def _random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


REF = {"c1": _random_seq(300, 1), "c2": _random_seq(200, 2)}

GFF_LINES = [
    "##gff-version 3",
    "c1\ttest\tCDS\t31\t120\t.\t+\t0\tID=cds-plus1;Parent=plus1;gene=plusA",
    "c1\ttest\tCDS\t151\t180\t.\t-\t0\tID=cds-minus1a;Parent=minus1;gene=minusB",
    "c1\ttest\tCDS\t211\t240\t.\t-\t0\tID=cds-minus1b;Parent=minus1;gene=minusB",
]

PLUS_CDS = REF["c1"][30:120]
MINUS_CDS = str(Seq(REF["c1"][150:180] + REF["c1"][210:240]).reverse_complement())


class Read(NamedTuple):
    contig: str
    start0: int  # 0-based leftmost reference position
    cigar: str
    seq: str
    reverse: bool = False
    mapq: int = 60
    qual: int = 40


def ref_read(contig: str, start0: int, length: int, reverse: bool = False, **kw) -> Read:
    """A read matching the reference exactly."""
    return Read(contig, start0, f"{length}M", REF[contig][start0 : start0 + length], reverse, **kw)


def snv_read(contig: str, start0: int, length: int, pos1: int, alt: str, reverse: bool = False, **kw) -> Read:
    """A read matching the reference except for `alt` at 1-based `pos1`."""
    seq = list(REF[contig][start0 : start0 + length])
    seq[pos1 - 1 - start0] = alt
    return Read(contig, start0, f"{length}M", "".join(seq), reverse, **kw)


def ins_read(contig: str, start0: int, length: int, after_pos1: int, ins: str,
             reverse: bool = False, eqx: bool = False, **kw) -> Read:
    """A read with `ins` inserted immediately after 1-based `after_pos1`."""
    left = after_pos1 - start0
    right = length - left
    ref = REF[contig][start0 : start0 + length]
    seq = ref[:left] + ins + ref[left:]
    m = "=" if eqx else "M"
    return Read(contig, start0, f"{left}{m}{len(ins)}I{right}{m}", seq, reverse, **kw)


def del_read(contig: str, start0: int, length: int, after_pos1: int, k: int, reverse: bool = False, **kw) -> Read:
    """A read with `k` reference bases deleted immediately after 1-based `after_pos1`."""
    left = after_pos1 - start0
    ref = REF[contig][start0 : start0 + length + k]
    seq = ref[:left] + ref[left + k :]
    return Read(contig, start0, f"{left}M{k}D{length - left}M", seq, reverse, **kw)


def alternating(n: int, factory, *args, **kw) -> List[Read]:
    """n reads from `factory`, alternating forward/reverse strand."""
    return [factory(*args, reverse=(i % 2 == 1), **kw) for i in range(n)]


def write_bam(path: Path, reads: Iterable[Read]) -> Path:
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": name, "LN": len(seq)} for name, seq in REF.items()],
    }
    tid = {name: i for i, name in enumerate(REF)}
    reads = sorted(reads, key=lambda r: (tid[r.contig], r.start0))
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for i, r in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name = f"read{i}"
            a.reference_id = tid[r.contig]
            a.reference_start = r.start0
            a.cigarstring = r.cigar
            a.query_sequence = r.seq
            a.query_qualities = pysam.qualitystring_to_array(chr(r.qual + 33) * len(r.seq))
            a.mapping_quality = r.mapq
            a.flag = 16 if r.reverse else 0
            out.write(a)
    pysam.sort("-o", str(path), str(unsorted))
    unsorted.unlink()
    pysam.index(str(path))
    return path


def write_vcf(path: Path, records: Iterable[tuple]) -> Path:
    """records: (contig, pos1, ref, alt, filter)"""
    lines = ["##fileformat=VCFv4.2"]
    lines += [f"##contig=<ID={n},length={len(s)}>" for n, s in REF.items()]
    lines += ['##FILTER=<ID=LowQual,Description="low">']
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for c, p, ref, alt, filt in records:
        lines.append(f"{c}\t{p}\t.\t{ref}\t{alt}\t50\t{filt}\t.")
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture
def ref_paths(tmp_path: Path):
    """Write the reference FASTA and GFF; returns (fasta_path, gff_path) as str."""
    fasta = tmp_path / "ref.fasta"
    fasta.write_text("".join(f">{n}\n{s}\n" for n, s in REF.items()))
    gff = tmp_path / "genes.gff"
    gff.write_text("\n".join(GFF_LINES) + "\n")
    return str(fasta), str(gff)


@pytest.fixture
def make_bam(tmp_path: Path):
    counter = {"n": 0}

    def _make(reads: Iterable[Read]) -> str:
        counter["n"] += 1
        return str(write_bam(tmp_path / f"sample{counter['n']}.bam", reads))

    return _make


@pytest.fixture
def make_gff(tmp_path: Path):
    """Write a GFF from a list of lines (no header needed); returns its path as str."""
    counter = {"n": 0}

    def _make(lines: Iterable[str]) -> str:
        counter["n"] += 1
        p = tmp_path / f"custom{counter['n']}.gff"
        p.write_text("##gff-version 3\n" + "\n".join(lines) + "\n")
        return str(p)

    return _make
