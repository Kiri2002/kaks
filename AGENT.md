# AGENT.md — working notes for AI agents

This file records the objective, rules and current state of the Rust port. Read it at the
start of every session and update it after each milestone.

## Objective

1. Port KaKs_Calculator 3.0 to **pure Rust**: no C/C++ code, no FFI, no C++ build step.
   Prefer the standard library; add third-party crates only when clearly justified.
2. Command-line tool only. There is no GUI. The installable package must contain the same
   four executables as the original build, but all lowercase:

   | Upstream executable | Our executable |
   | --- | --- |
   | `KaKs` | `kaks` |
   | `KnKs` | `knks` |
   | `AXTConvertor` | `axtconvertor` |
   | `ConPairs` | `conpairs` |

   These are four separate binaries, exactly like the upstream package — not extra
   subcommands of `kaks`.
3. Deliver both a usable command-line tool and a reusable crate ("craft").
4. The agent may commit and push directly to `origin main`.
5. Work in milestones. After finishing each part: run the tests, commit, push, then
   report what was done, **recommend the next step, and ask the user before continuing**.

## Workspace and reference

- Rust repository (this directory): <https://github.com/Kiri2002/kaks>.
- C++ reference checkout used for formulas and golden output:
  `../KaKs_Calculator-3.0` (<https://github.com/Kiri2002/KaKs_Calculator-3.0>).
  If it is missing:

  ```sh
  git clone https://github.com/Kiri2002/KaKs_Calculator-3.0.git ../KaKs_Calculator-3.0
  ```

- Build the C++ reference programs:

  ```sh
  cd ../KaKs_Calculator-3.0/bin && make KaKs KnKs AXTConvertor ConPairs
  ```

- Original project and credit: <https://ngdc.cncb.ac.cn/biocode/tools/BT000001>.
- Citation: Zhang Z. KaKs_Calculator 3.0: calculating selective pressure on coding and
  non-coding sequences. *Genomics, Proteomics and Bioinformatics* (2022) 20(3):536–540.
  <https://doi.org/10.1016/j.gpb.2021.12.002>.

### Important C++ source files

| File | Contents |
| --- | --- |
| `KaKs.cpp`, `KaKs_main.cpp` | CLI, AXT reading, validation, method dispatch |
| `base.cpp`, `base.h` | genetic codes, sequences, GC, output formatting, Fisher test |
| `NG86.cpp` | `NONE` and `NG` methods |
| `LWL85.cpp`, `LPB93.cpp` | Li-series approximate methods (normal and modified) |
| `GY94.cpp`, `YN00.cpp`, `MYN.cpp` | maximum-likelihood methods |
| `MSMA.cpp` | model selection and model averaging; candidate models |
| `KnKs.cpp` | non-coding-sequence calculations |
| `AXTConvertor.cpp`, `ConcatenatePairs.cpp` | helper programs |

## Non-negotiable rules

- **Pure Rust only.** Never call, link or shell out to the C++ code from the Rust tool.
  The C++ programs are used only during development to produce golden output.
- **CLI only, no GUI.**
- Keep the crate and the binary in the same package; expose calculations as public
  library functions instead of duplicating logic in `main`.
- Match the upstream output format, column order and float formatting on valid inputs.
  Use `tests/data/*.kaks` golden files for byte-for-byte comparisons.
- Correct, well-defined behaviour is more important than reproducing crashes or
  undefined behaviour. Record intentional deviations in README.md.
- Commit and push after every completed, tested milestone (`git push origin main`).
- Do not commit `target/`, binaries generated from C++, or throw-away output files.
- The final release must expose exactly the four lowercase binaries listed in the
  objective (`kaks`, `knks`, `axtconvertor`, `conpairs`). Use one shared library crate
  and four small binary entry points.

## Git access

- `origin` is <https://github.com/Kiri2002/kaks> (or the equivalent SSH URL when HTTPS
  credentials are not configured in the workspace).
- Never commit credentials or change the global git identity.
- Push each tested milestone with `git push origin main`.

## Milestone workflow

1. Pick the next unchecked roadmap item below.
2. Read the corresponding C++ code and formulas carefully. Note floating-point
   operation order and formatting quirks.
3. Implement it in Rust, preferably as a pure function that returns an `Estimate`.
4. Build/run the C++ reference and add golden output to `tests/data/` when a new method
   is added.
5. Run `cargo fmt --check`, `cargo test`, and (when available)
   `cargo clippy --all-targets -- -D warnings`.
6. Update README.md's status table and the checklist in this file.
7. `git add`, commit, push to `origin main`.
8. Finish with a short report: what changed, how it was verified, the recommended next
   step, and a question asking the user to confirm that next step.

## Current roadmap

- [x] Repository documentation (`README.md`, `AGENT.md`), `.gitignore`, crate scaffold
- [x] AXT reader, pair normalisation (gap/stop removal), output formatter
- [x] `NONE` method
- [x] `NG` method
- [x] `LWL` (Li–Wu–Luo 1985)
- [x] `LPB` (Li 1993 / Pamilo–Bianchi 1993)
- [x] `MLWL` (modified LWL85)
- [x] `MLPB` (modified LPB93)
- [x] `GY` (Goldman–Yang 1994, HKY model)
- [x] `YN` (Yang–Nielsen 2000)
- [x] `MYN` (modified YN, Zhang et al. 2006)
- [x] `MS` model selection and `MA` model averaging; `-d` details output
- [x] Restore `MA` as the default method
- [x] `knks` binary (port of `KnKs`) for non-coding sequences
- [x] `axtconvertor` and `conpairs` binaries (ports of `AXTConvertor` and `ConPairs`)
- [x] Rustdoc, library examples, CI, crates.io readiness
- [x] Prepare `v0.1.0` release notes and annotated tag
- [x] Publish version 0.1.0 to crates.io
- [x] Publish version 0.1.1 with the corrected license
- [ ] Optionally create a GitHub Release page from `v0.1.1`
- [ ] Optionally provide prebuilt binaries

## Architecture

```text
.github/workflows/ci.yml  GitHub Actions: format, lint, test, docs, package
.github/workflows/release.yml  cross-platform release builds and draft GitHub Releases
examples/library_usage.rs  runnable library API example
src/
  lib.rs           re-exports the public API
  main.rs          `kaks` entry point; calls cli::run
  bin/
    axtconvertor.rs  `axtconvertor` entry point
    conpairs.rs      `conpairs` entry point
    knks.rs          `knks` entry point
  cli.rs           argument parsing, file orchestration, console output
  axt.rs           AXT record parser
  axt_convertor.rs AXTConvertor port: Clustal/MSF/NEXUS/PHYLIP/PIR -> AXT
  concatenate_pairs.rs  ConPairs port
  knks.rs          KnKs port: non-coding HKY distance, optional coding Ks, runner
  seq.rs           pair validation/filtering, PairSeqs, GC content
  genetic_code.rs  NCBI genetic code tables 1-33 and codon helpers
  eigen.rs         shared Householder/QL eigendecomposition used by GY, YN and MYN
  methods/         Estimate and method implementations
    ng86.rs        NONE, NG
    li.rs          LWL, LPB, MLWL, MLPB
    gy/            GY-HKY: model, optimizer (BFGS), codon rate-matrix eigen, code tables
    yn.rs          YN, plus shared F3x4, F84, site-count and transition-matrix helpers
    myn.rs         MYN: TN93 transition-rate estimation and Ka/Ks correction
    msma.rs        MS/MA: 14-model selection, Akaike weights, parameter averaging
  output.rs        22-column header and row formatting
  stats.rs         Fisher exact test, log-factorial, C++-compatible float formatting
  constants.rs     NA and SMALL_VALUE sentinels
```

`Estimate` mirrors the C++ `Base` result fields: `ka`, `ks`, `s`, `n`, `sd`, `nd`,
`snp`, `t`, `l`, `si`, `vi`, `kappa`, `gc`, `ln_l`, `aicc`, `akaike_weight`, `model`,
`length`, `method`.

## Behavioural details to preserve

- **Output formatting** (`Base::parseOutput`):
  - 22 tab-separated columns, header once at the top of the file.
  - numbers use C++ `std::ostream` default formatting: 6 significant digits, general
    format (like `printf("%g")` with precision 6), e.g. `1.44981e-19`, `1e-05`.
  - `Ka`, `Ks`, `S-Sites`, `N-Sites`, `Divergence-Distance`, and (with `>`) `Syn-Subs`,
    `Nonsyn-Subs` are `NA` when below `SMALLVALUE` (1e-6); `Ka/Ks` is `NA` if `Ks` is
    small or either value is the `-1` sentinel.
  - `ML-Score`, `AICc`, `Akaike-Weight` use `-1` as the NA sentinel; empty model strings
    print as `NA`.
  - `Fold-Sites` prints `L[0]:L[2]:L[4]`; `Fold-Syn-Subs` prints `Si[0]:Si[2]:Si[4]` when
    non-zero, etc., with `KAPPA` initialized to six 1s.
- **Pair filtering** (`KaKs::checkValid`): sequence is split into two equal halves after
  concatenating sequence lines; each half must be a multiple of 3 nucleotides; codons
  with a gap, an invalid base or a stop codon in either sequence are removed from both
  sequences. `Length` is the number of nucleotides left in one sequence.
- **GC** (`Base::getGCContent`): computed on the concatenation of both filtered
  sequences; `GC[0]` is the whole-sequence GC and `GC[1..3]` are the three codon
  positions. Output looks like `GC(1:2:3)`.
- **NG/NONE** (`NG86.cpp`): per-codon site counting with a `stop/3` penalty, codon-pair
  difference counting over replacement pathways, path averaging, and rescaling
  `S`/`N` to the sequence length. `NG` applies `1 - 4p/3` Jukes–Cantor correction;
  `NONE` does not. `t = (S*Ks + N*Ka)/(S + N)`.
- **Li series** (`LWL85.cpp`, `LPB93.cpp`): count `L[0]`, `L[2]`, `L[4]` codon-fold
  sites and path-averaged transition/transversion counts (`Si`, `Vi`). `LWL85` uses a
  simple transition rule (including the special CGA/AGA and CGG/AGG first-position
  handling); `MLWL`/`MLPB` use the Tzeng et al. (2004) rule with Ile/Met and Arg special
  cases. `MLWL` additionally uses kappa-dependent `S`/`N` formulas; `LPB`/`MLPB` use
  the LPB Ka/Ks formulas. Note the hardcoded Ile/Arg codon cases are independent of the
  selected genetic code, as in the reference.
- **GY** (`GY94.cpp`): the command-line method is `GY-HKY` (Method column `GY-HKY`,
  Model column `HKY`). It implements the HKY codon model with F3x4 frequency estimates,
  a reversible codon rate matrix (`ncode` states: 61 for the standard code, 60 for
  vertebrate mitochondrial), eigendecomposition, numeric gradients, BFGS optimisation
  and a quadratic line search. The reference seeds a deterministic LCG
  (`w_rndu = 123456757`), and the optimizer bounds/initial values must be kept identical
  for byte-stable results. The GY code uses its own PAML-style 64-codon table, selected
  by `NCBI_code - 1` and falling back to row 0 (universal) when that index exceeds 11;
  codon-frequency presence flags still use the selected NCBI code. A codon that is a
  stop only under the internal GY table is rejected with a clear error instead of
  reproducing the C++ undefined behaviour. ML-Score is the negated minimised negative
  log-likelihood; Akaike-Weight is NA; the Method column is `GY-HKY`.
- **YN** (`YN00.cpp`): Yang–Nielsen 2000. The implementation follows the PAML-derived
  reference: F3x4 codon frequencies with stop codons removed and rescaled; kappa from
  0-fold and fourfold third-position sites with F84; then up to 10 iterations updating
  the 64-codon transition matrix `P = exp(Q t)`, pathway-weighted differences and F84
  distances. It uses the selected NCBI genetic-code table. `S` and `N` are averaged
  over both sequences; `snp` counts nucleotide differences; `sd`/`nd` are path-averaged.
  F84 falls back HKY85 → K80 → JC69 with the reference thresholds and caps. Its
  standard-error outputs are not part of the YN result and are omitted. The output uses
  Method `YN`, `Fold-*` columns NA (L/Si/Vi stay zero), kappa pattern
  `kappa:kappa:1:1:1:1`, ML-Score/AICc/Akaike-Weight/Model NA, and `t` recomputed as
  `(S*Ks + N*Ka)/(S+N)`. A fresh YN state is used per pair, matching the reference,
  which constructs a new `YN00` for each pair.
- **MYN** (`MYN.cpp`, a subclass of `YN00`): inherits YN's `Run` and F3x4 frequencies,
  but estimates separate pyrimidine (`T<->C`, `kappatc`) and purine (`A<->G`, `kappaag`)
  transition rates with a TN93 correction from 0-fold and fourfold sites. Failed
  corrections use the reference default of 2; Ka/Ks TN93 corrections fall back to YN's
  F84 routines. The separate rates are used in site counts and the codon transition
  matrix. It iterates up to 100 rounds (tolerance `5e-8`) starting from `t=0.09` and
  `omega=0.5`. Transition classes are counted separately; when every path passes
  through a stop, `nts1=nts2=0.25` and `ntv` is 1.5 (two differences) or 2.5 (three).
  `Sd`/`Nd` are stored before the optional `Sd>S`/`Nd>N` rescaling used for distance
  correction, so the output can show the unscaled counts. The output uses Method `MYN`,
  kappa pattern `kappatc:kappaag:1:1:1:1`, Fold/ML/AICc/Akaike-Weight/Model NA, and the
  recomputed divergence distance. The scalar overall kappa computed by the reference is
  not used by MYN's overridden matrix and is not emitted. As with YN, each pair gets a
  fresh calculator.
- **MS/MA** (`MSMA.cpp`): `MS` fits the 14 candidate GY models in the reference order
  (`JC`, `F81`, `K2P`, `HKY`, `TNEF`, `TN`, `K3P`, `K3PUF`, `TIMEF`, `TIM`, `TVMEF`,
  `TVM`, `SYM`, `GTR`) and selects the smallest AICc, using the first model on ties.
  Akaike weights use the reference double-loop formula with the `>709`/`<-709` clamp
  (replaced by `700`/`-700`). Details rows retain their AICc and model, and have the
  computed Akaike weight; the selected `MS` row replaces the Method column with `MS`.
  `MA` reuses the same 14 fits and averages `3 * GY.t`, omega, all 64 codon frequencies,
  and the first five substitution rates using the reference indicator matrix
  (K2P/HKY/TNEF/TN use rates 0–1; K3P/K3PUF/TIMEF/TIM use 0–3;
  TVMEF/TVM/SYM/GTR use 0–4). A rate whose weight sum is below `1e-50` becomes 1. The
  averaged parameters are evaluated once in a GY engine with `nkappa=5` and no
  model-specific rate/frequency constraints; our implementation uses the GTR engine
  for this unconstrained case, matching the reference's empty model name. MA output has
  Method `MA`, AICc/Akaike-Weight/Model NA, and `t = blength/3`. `-d` writes 14 rows
  per pair for MS/MA runs (including MA-only runs) and a header-only file otherwise.
  The CLI computes the 14 fits once per pair when both MS and MA are selected.
- **Fisher exact test** (`Base::fisher`): use the same log-factorial approximation and
  two-tailed summation as the C++ code.
- **axtconvertor** (`AXTConvertor.cpp`): auto-detect Clustal, PHYLIP, MSF, NEXUS and
  PIR alignments in that order, then write every pairwise sequence combination as
  `name_i&name_j`. Parser details to keep: trim removes spaces/control characters
  anywhere; `isBlank` treats a line as blank when it has no alphanumeric characters;
  `pushintoVector` merges sequences with the same name and removes a trailing
  non-alphabetic character before trimming; Clustal retries after a leading space.
  Intentional deviations: PHYLIP detection requires the dimension line to start with a
  number (the reference scans for any digit and can misdetect PIR headers), NEXUS stops
  at the `;` terminator even when `END;` follows (the reference's blank check skips
  `;`), and out-of-bounds/EOF cases return errors instead of reading past the vector.
- **conpairs** (`ConcatenatePairs.cpp`): read AXT pairs, split each record's
  concatenated sequence at its midpoint, concatenate the first halves and the second
  halves separately, and prefix the output with `Concatenate-<input filename>`.
- **knks** (`KnKs.cpp`): parse non-coding AXT pairs and calculate base frequencies,
  transitions/transversions and the HKY distance. If `-j` is an AXT file, validate each
  coding pair with the selected genetic code and infer `Ks` with the GY-HKY engine;
  if `-j` is numeric, use that as `Ks` and emit `NA` for all CDS columns. `-d <file>`
  writes the 22-column coding details. Reference quirks to preserve: the GY engine is
  constructed once and its random state carries across coding pairs; the non-coding
  `nc_GC` accumulator is not reset between pairs; and the internal GY genetic-code row
  is fixed at 0 (universal) even when `-c` is supplied, while filtering and codon
  frequency-presence flags use the selected NCBI code. The non-coding `Length` counts
  only positions where both bases are valid after skipping gaps/unknowns. Invalid
  coding pairs are skipped with a warning rather than emitting stale statistics. The
  upstream help text describes `-d` as 0/1, but the actual parser takes a filename; the
  Rust CLI follows the actual behavior.
- **Method order**: results are emitted in the C++ dispatch order, not in the order
  options are given: `NONE`, `NG`, `LWL`, `MLWL`, `LPB`, `MLPB`, `GY`, `YN`, `MYN`,
  `MS`, `MA`. `-m ALL` selects all except `NONE`.

## Verification

```sh
cargo fmt --check
cargo test
cargo clippy --all-targets -- -D warnings   # if clippy is installed
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps
cargo package --allow-dirty --locked
```

CI runs these checks (with a clean tree for `cargo package --locked`) on every push to
`main` and on pull requests.

The release workflow (`.github/workflows/release.yml`) is triggered by `v*` tags or
`workflow_dispatch` with a tag input (plus an optional `replace_draft` input). It
creates a draft GitHub Release, then builds Linux x86_64, Windows x86_64 and Apple
Silicon macOS in parallel. Each platform uploads its final archive to the draft as soon
as its own build finishes, without waiting for other platforms. A final job adds
`SHA256SUMS.txt` after all builds succeed. The archives contain the four binaries plus
`LICENSE`, `README.md` and `CHANGELOG.md`; archive names use
`kaks-<version>-linux-x86_64.tar.gz`, `kaks-<version>-windows-x86_64.zip` and
`kaks-<version>-macos-arm64.tar.gz`. No Actions artifacts are used, so downloaded
files are not double-compressed. The workflow uses the workflow `GITHUB_TOKEN`
(`contents: write`), never replaces a published release, and only replaces an
existing draft when `replace_draft` is enabled.

Golden-output regeneration (from inside this repository, with the C++ reference
available at `../KaKs_Calculator-3.0`):

```sh
cd ../KaKs_Calculator-3.0/bin && make KaKs
./KaKs -i ../../kaks/tests/data/coding.axt -o ../../kaks/tests/data/coding.ng.kaks -m NG
./KaKs -i ../../kaks/tests/data/coding.axt -o ../../kaks/tests/data/coding.none.kaks -m NONE
```

When adding a method, add a corresponding `<method>.kaks` golden file and a test that
compares the Rust output byte-for-byte.

## Known gaps / temporary decisions

- All `kaks` methods are implemented and `MA` is the default, matching upstream.
- The crate has no dependencies yet; keep it that way unless a dependency clearly
  improves correctness or maintainability.
- All four required executables (`kaks`, `knks`, `axtconvertor`, `conpairs`) are now
  present as lowercase binaries.
- MS/MA golden tests use `tests/data/coding.single.axt` because they fit 14 models per
  pair; full combined reference outputs are in `tests/data/coding*.msma.*`. The test
  profile uses `opt-level = 2` to keep `cargo test` practical while retaining debug
  assertions.
- Version `0.1.1` is published on crates.io and documented on docs.rs. The `v0.1.1`
  annotated tag and release notes are in place. Optional follow-ups are a GitHub Release
  page and prebuilt binaries.
- The originally published `0.1.0` remains available with `GPL-3.0-only` metadata
  because published version metadata is immutable; `0.1.1` carries
  `GPL-3.0-or-later`.

## Milestone log

- **2026-12-29** — Initial crate. Added AXT parsing, pair filtering, the 22-column output
  formatter, Fisher exact test, C++-compatible float formatting, and the `NONE` and `NG`
  methods. Golden tests compare the binary against the C++ reference for `NG`, `NONE`,
  genetic code 2, method dispatch order and the temporary default. All tests, `cargo fmt`
  and `cargo clippy -D warnings` pass.
- **2026-12-29** — Ported the Li-series methods `LWL`, `LPB`, `MLWL` and `MLPB` from
  `LWL85.cpp` and `LPB93.cpp`, including the LWL85 special CGA/AGA and CGG/AGG handling,
  the Tzeng et al. modified transition rules, and the MLWL kappa-dependent site counts.
  Added byte-for-byte golden tests for each method with the standard code and with
  genetic code 2. All tests, `cargo fmt` and `cargo clippy -D warnings` pass.
- **2026-12-29** — Ported `GY` (Goldman–Yang 1994, HKY model) from `GY94.cpp`,
  including the PAML-style genetic-code tables, pattern folding, F3x4 frequencies,
  eigen-decomposition, deterministic RNG, BFGS optimizer and line search. Golden tests
  for the standard code and genetic code 2 are byte-for-byte identical to the C++
  reference. All tests, `cargo fmt` and `cargo clippy -D warnings` pass.
- **2026-12-29** — Recorded the binary-name requirement from the user: the package must
  contain the same four executables as upstream KaKs_Calculator, but lowercase
  (`kaks`, `knks`, `axtconvertor`, `conpairs`). These are separate binaries, not
  subcommands of `kaks`.
- **2026-12-29** — Ported `axtconvertor` (AXTConvertor) and `conpairs` (ConPairs) from
  the C++ helper programs. Added format fixtures and byte-for-byte golden tests for
  Clustal, MSF, NEXUS, PHYLIP and PIR, plus ConPairs against `examples/coding.axt`,
  and safe handling for parser edge cases that crash or fool the reference. All tests,
  `cargo fmt` and `cargo clippy -D warnings` pass.
- **2026-12-29** — Ported the `knks` binary from `KnKs.cpp`: non-coding HKY distance,
  numeric-rate and coding-file `Ks` modes, coding-details output and the stateful GY
  inference path. Refactored the GY engine to be reusable so its RNG state carries
  across pairs as in the reference. Reproduced the carried non-coding GC accumulator
  and the reference's fixed universal internal GY code row. Golden tests cover
  coding-file, numeric-rate and genetic-code-2 outputs. All tests, `cargo fmt` and
  `cargo clippy -D warnings` pass.
- **2026-12-29** — Ported `YN` (Yang–Nielsen 2000) from `YN00.cpp`: F3x4 frequencies,
  kappa estimation, F84 distance fallbacks, pathway-weighted synonymous/nonsynonymous
  differences, and the iterated codon transition-probability matrix. Extracted the
  shared Householder/QL eigendecomposition routines into `src/eigen.rs` for GY and YN.
  Golden tests cover both standard and vertebrate mitochondrial genetic codes. All
  tests, `cargo fmt` and `cargo clippy -D warnings` pass.
- **2026-12-29** — Ported `MYN` (modified YN, Zhang et al. 2006) from `MYN.cpp`:
  separate pyrimidine/purine transition rates, TN93 corrections with F84 fallback,
  transition-class pathway counting, and the 100-round iteration. Extracted YN's
  frequency, site-count, transition-matrix and F84 helpers for reuse. Golden tests
  cover both standard and vertebrate mitochondrial genetic codes. All tests,
  `cargo fmt` and `cargo clippy -D warnings` pass.
- **2026-12-29** — Ported `MS` model selection and `MA` model averaging from
  `MSMA.cpp`: 14-model GY fitting, AICc selection, reference Akaike weights, `-d`
  candidate-model details, and parameter averaging evaluated through the GY engine.
  Restored `MA` as the default method and made `-m ALL` usable. The CLI shares one
  14-model fit per pair when MS and MA are both requested. Added MS/MA golden tests for
  both genetic codes on a single-pair fixture, full combined reference outputs, and an
  optimized test profile. All tests, `cargo fmt` and `cargo clippy -D warnings` pass.
- **2026-12-29** — Completed documentation and release preparation: documented all
  public items and enabled `#![warn(missing_docs)]` plus `#![forbid(unsafe_code)]`,
  added the runnable `examples/library_usage.rs` example, crates.io metadata, a GitHub
  Actions CI workflow covering formatting, linting, tests, docs, release builds and
  package verification, and README CI/release documentation. The crate name `kaks` was
  available on crates.io when checked; publication itself remains a maintainer step.
- **2026-12-29** — Prepared the `v0.1.0` release: added `CHANGELOG.md`, updated release
  status, and created and pushed the annotated `v0.1.0` tag. CI run #1 passed all
  checks. Publishing to crates.io remains a maintainer step.
- **2026-12-29** — Published `kaks` 0.1.0 to crates.io and verified the crate listing
  (version, binaries, license, repository and docs.rs link). The crates.io API token was
  supplied directly by the maintainer and used only as an ephemeral environment
  variable; it is not stored in the repository.
- **2026-12-29** — Corrected the repository license declaration from `GPL-3.0-only` to
  `GPL-3.0-or-later` in `Cargo.toml`, README and changelog. The published crates.io
  `0.1.0` release still carries `GPL-3.0-only`; a `0.1.1` release is required to update
  the crates.io metadata.
- **2026-12-29** — Released and published `kaks` 0.1.1 with `GPL-3.0-or-later` metadata.
  The original `0.1.0` remains available with its `GPL-3.0-only` metadata.
- **2026-12-29** — Reworked the release workflow to create the draft Release first and
  upload each platform archive directly to it as soon as that platform's build
  finishes. Removed Actions artifacts (avoiding nested ZIP/TAR.GZ downloads), added a
  final checksum job, and added an optional `replace_draft` input for manual dispatches.
