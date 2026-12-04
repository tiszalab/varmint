# Changelog

## 0.3.0 — 2026-12-04

This release fixes several bugs that changed results silently. **If you used varmint 0.2.0 or earlier, check the "Effect on existing results" section below.**

### Effect on existing results

Output from 0.2.0 and earlier is wrong in these cases:

- **Insertions were never reported** ([#5](https://github.com/tiszalab/varmint/issues/5)). No `INS` rows were produced, so insertion allele frequencies and frameshift/in-frame insertion effects were missing.
- **Depth was capped at 8000 reads** ([#6](https://github.com/tiszalab/varmint/issues/6)). At positions with more reads, `depth`, `allele_count` and `AF` were computed from an arbitrary subset of 8000 reads.
- **Consensus ambiguity codes included every allele seen** ([#8](https://github.com/tiszalab/varmint/issues/8)). Where no allele reached `--consensus-af`, low-frequency (often error) alleles were added to the IUPAC code, e.g. `D` instead of `R`, or `N` at deep coverage.
- **Consensus proteins from multi-segment minus-strand CDS were scrambled** ([#9](https://github.com/tiszalab/varmint/issues/9)). The segments were translated in the wrong order. Single-segment genes and plus-strand genes were not affected.
- **An unreadable `--vcf` was silently ignored** ([#7](https://github.com/tiszalab/varmint/issues/7)). `VCF_PASS` was all empty with no error, e.g. if the path had a typo.

SNV calls, deletions, coding annotation and the consensus FASTA at unambiguous positions are otherwise unchanged.

### Changed

- **Python 3.11 or newer is now required** (was 3.9).
- `--consensus-af` now adds alleles in order of frequency until their combined AF reaches the threshold; one allele gives that base, several give an IUPAC ambiguity code (the same rule as iVar consensus `-t`).
- A missing or unreadable `--vcf` is now an error.

### Added

- `--max-depth N` caps the reads considered per position. The default, `0`, means no limit.
- End-to-end test suite on synthetic BAMs, run in CI on Python 3.11–3.15 with both Polars 1.x and 2.x ([#4](https://github.com/tiszalab/varmint/issues/4)).

### Fixed

- `uv.lock` was out of sync with `pyproject.toml` ([#14](https://github.com/tiszalab/varmint/issues/14)).

## Earlier releases

See the [GitHub releases](https://github.com/tiszalab/varmint/releases) for 0.2.0 and 0.1.0.
