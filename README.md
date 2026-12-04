# varmint 🦝

Sequence variant processor: compute allele frequencies from BAM against FASTA and annotate coding effects using GFF CDS features. Add a VCF to report on "statistically significant" variants from your favorite variant caller.

**USE CASES:** Small genomes, like viruses or plasmids. `varmint` readily handles multiple segments or contigs from a reference .fasta and .gff.

This software package will likely handle bacterial genomes (1-10 MB in size) without issue, but it hasn't been tested.

> NOTE: This is a foray into LLM-driven coding. I (MJT) hardly wrote any code.
> That said, I think the codebase is quite robust.
> Please consider this extremely open source and PRs are more than welcome.

> **Upgrading from 0.2.0?** Version 0.3.0 fixes bugs that changed results (insertions, depth over 8000 reads, consensus). See [CHANGELOG.md](CHANGELOG.md).

## Install from the latest release

Install directly from the v0.3.0 release tarball (no git clone required):

```bash
pip install https://github.com/tiszalab/varmint/archive/refs/tags/v0.3.0.tar.gz
```

or with `uv` (installs as a persistent tool):

```bash
uv tool install https://github.com/tiszalab/varmint/archive/refs/tags/v0.3.0.tar.gz
```

or run directly without a persistent install:

```bash
uv run --with https://github.com/tiszalab/varmint/archive/refs/tags/v0.3.0.tar.gz varmint [args...]
```

Test that `varmint` is accessible:

```bash
varmint -h
```

Requires Python 3.11 or newer.

Dependencies (installed automatically):
- polars 1.x or 2.x (DataFrame/TSV)
- pysam (BAM pileups)
- biopython (FASTA/GFF parsing, translation)

## Install from a local clone

*This will install `varmint` into whichever environment (e.g. conda env) that you are in.*

```bash
cd /path/to/varmint/

pip install .
```

### Install/run with `uv` (local)

Option A: Install as a tool (adds `varmint` to your PATH)

```bash
uv tool install .
varmint --help
```

Option B: Run within a project environment (no global tool install)

```bash
uv run python -m varmint_cli --help
uv run varmint -b sample.bam -r ref.fasta -g genes.gff -o variants.tsv
```

Option C: Editable dev install in a uv-managed venv

```bash
uv venv
source .venv/bin/activate
uv pip install -e .
varmint --help
```

## Usage

```bash
varmint \
  --bam sample.bam \
  --ref reference.fasta \
  --gff genes.gff \
  --vcf variants.vcf \
  --out variant_stats.tsv \
  --min-base-qual 20 \
  --min-depth 10
```

**Ensure your BAM is coordinate-sorted and indexed (`.bai`).**

All reads at a position are counted by default. `--max-depth N` caps the reads considered per position (`0` = no limit). Versions up to 0.2.0 silently capped depth at 8000 reads, pysam's default.

### Coding annotation from the GFF

- **Genetic code:** `--transl-table N` sets the NCBI genetic code (default 1, standard). For translation of codons, tables 1 and 11 are identical. Use 4 for *Mycoplasma*/*Spiroplasma* and TGA-recoded phages, 15 for TAG-recoded phages (the convention prodigal-gv uses). A `transl_table=N` attribute on a CDS line in the GFF (written by NCBI, Bakta, Pharokka and others) overrides `--transl-table` for that CDS.
- **Phase:** the GFF phase of a CDS's 5'-most segment is respected, so partial genes (e.g. at contig edges) are read in the correct frame. Bases before the first complete codon are reported as coding with `effect = partial_codon` and no codon fields.
- **Strand:** CDS with strand `.` or `?`, or whose segments disagree on strand, are skipped with a warning and treated as non-coding.

### Parallel Processing

Use the `--threads` flag to process contigs in parallel for faster execution on multi-core systems:

```bash
varmint \
  --bam sample.bam \
  --ref reference.fasta \
  --gff genes.gff \
  --out variants.tsv \
  --threads 4
```

### Consensus FASTA Output

Generate a consensus FASTA file alongside the TSV output:

```bash
varmint \
  --bam sample.bam \
  --ref reference.fasta \
  --gff genes.gff \
  --out variants.tsv \
  --consensus consensus.fasta \
  --consensus-af 0.5
```

At each position, single-base alleles (reference and SNVs) are taken in order of allele frequency until their combined AF reaches `--consensus-af` (default 0.5). If one allele is enough, that base is written; otherwise the IUPAC ambiguity code for all included alleles is written (e.g. A 0.49 + G 0.48 at 0.5 → `R`). This is the same rule as iVar's consensus `-t`. Positions with no coverage, or where too few reads have A/C/G/T to reach the threshold, are `N`.

Indels are not yet included in the consensus: it keeps reference coordinates.

## Output Data Dictionary

| Column | Type | Description |
|---|---|---|
| contig | str | Reference contig/chromosome ID. Must match the FASTA. |
| pos | int (1-based) | Genomic position (1-based). |
| var_type | str | Variant type: REF (reference row), SNV, INS, DEL. |
| allele_type | str | Allele row type: ref (reference allele) or alt (variant allele). |
| ref_seq | str | Reference base for SNVs, or left-anchored reference allele for indels (e.g., A for SNV; ACG for deletion of CG). |
| alt_seq | str or null | Alt base for SNVs, or left-anchored alt allele for indels (e.g., AT for insertion of T after A). Null for reference rows. |
| depth | int or null | Total read depth at the position after filtering (MAPQ, base qual, etc.). |
| allele_count | int or null | Number of reads supporting this allele (for REF rows, count of the reference base). |
| allele_avgq | float or null | Mean base quality of bases supporting this allele (available for SNVs and insertions; deletions are null). |
| allele_avgmq | float or null | Mean mapping quality of reads supporting this allele. |
| strand_bias_p | float or null | Fisher's exact two-sided p-value for strand bias of the alt vs ref (null for ref rows or insufficient data). |
| ref_fwd | int or null | Forward-strand reads supporting the reference allele. |
| ref_rev | int or null | Reverse-strand reads supporting the reference allele. |
| alt_fwd | int or null | Forward-strand reads supporting the alternate allele (null for REF rows). |
| alt_rev | int or null | Reverse-strand reads supporting the alternate allele (null for REF rows). |
| AF | float or null | Allele frequency (allele_count / depth). |
| ts_tv | str or null | For SNVs: "Ts" (transition) or "Tv" (transversion). Null for indels and reference rows. |
| VCF_PASS | str or null | From input VCF FILTER for matching (contig, pos, ref, alt): "PASS" or semicolon-joined filter names. Null if no matching VCF allele or when no VCF provided. |
| is_coding | bool | True if allele overlaps a CDS feature. |
| gene | str or null | Gene name/ID for overlapping CDS (if available). |
| transcript_id | str or null | Transcript ID for overlapping CDS. |
| strand | "+"/"-" or null | Strand of the overlapping CDS. |
| codon_ref | str or null | Reference codon (for coding SNVs/indels when determinable). |
| codon_alt | str or null | Alternate codon (for coding SNVs/indels when determinable). |
| aa_ref | str or null | Reference amino acid (single-letter; when determinable). |
| aa_alt | str or null | Alternate amino acid (single-letter; when determinable). |
| codon_index | int or null | 1-based index of the affected codon within the CDS segment. |
| codon_pos | int (1–3) or null | Position within the codon (1, 2, or 3). |
| effect | str or null | Predicted effect: synonymous, missense, nonsense, stop_loss, frameshift, inframe_insertion, inframe_deletion, partial_codon (base before the first complete codon of a CDS with phase > 0), unknown. |

