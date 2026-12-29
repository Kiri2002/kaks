# Changelog

All notable changes to this project are documented in this file. The format is based
on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres
to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.1] - 2026-12-29

### Changed

- Corrected the project license metadata to GPL-3.0-or-later.

## [0.1.0] - 2026-12-29

### Added

- Initial pure-Rust port of KaKs_Calculator 3.0.
- Four lowercase executables matching the upstream package: `kaks`, `knks`,
  `axtconvertor`, and `conpairs`.
- All `kaks` methods: `NONE`, `NG`, `LWL`, `LPB`, `MLWL`, `MLPB`, `GY-HKY`, `YN`, `MYN`,
  `MS`, and `MA`. `MA` is the default, and `-m ALL` is supported.
- Candidate-model details with `-d` for `MS` and `MA`, covering all 14 GY models.
- Non-coding estimates in `knks`, with either a fixed neutral rate or `Ks` inferred
  from adjacent coding sequences.
- Alignment conversion from Clustal, MSF, NEXUS, PHYLIP, and PIR to AXT, plus AXT pair
  concatenation.
- NCBI genetic codes 1–33, reference-compatible output formatting, and a reusable
  library API with the runnable `examples/library_usage.rs` example.
- Golden tests for the standard and vertebrate mitochondrial genetic codes, including
  full combined `MS`/`MA` reference outputs.
- GitHub Actions CI and crates.io metadata.

### Notes

- The crate has no external dependencies.
- `MS` and `MA` fit 14 maximum-likelihood codon models per sequence pair and are
  substantially slower than the single-model methods.
- The implementation reproduces documented reference quirks where they affect output;
  see the README and `AGENT.md`.
