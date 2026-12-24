# Third-Party Notices & Attribution

## Project Code License

All Zig source code (`src/`), build scripts (`build.zig`, `build.zig.zon`), Lean 4 formal proofs (`proofs/`), and verification scripts (`scripts/`) in `zmsa` are licensed under the **MIT License** (see [LICENSE](LICENSE)).

`zmsa` is a clean-room Zig implementation written from published bioinformatics algorithms and peer-reviewed substitution matrices. **No GPL/LGPL source code was copied or linked into `zmsa`.**

## Direct Dependencies

| Dependency | License | Usage |
| --- | --- | --- |
| [`N283T/zbiokit-commons`](https://github.com/N283T/zbiokit-commons) (`v0.11.2`) | MIT License | FASTA/A3M/Stockholm parsing, transparent `.gz`/`.zst`/`.lz4` decompression, persistent thread `Team`, `parallelForRange`, SIMD bitmask helper |

## External Benchmark & Oracle Tools (Not Bundled)

These packages are invoked exclusively by the standalone Python verification script (`scripts/verify_zmsa_oracle.py`) via `uv run` and are **not** linked, bundled, or distributed with `zmsa`:

| Tool | Upstream License | Notes |
| --- | --- | --- |
| [`refresh-bio/FAMSA`](https://github.com/refresh-bio/FAMSA) / [`pyfamsa`](https://pypi.org/project/pyfamsa/) | GPL-3.0 (`FAMSA`) / GPL-3.0-or-later (`pyfamsa`) | External reference aligner used for runtime and quality benchmarking only. No FAMSA source code is copied into `zmsa`. |
| [`Biopython`](https://biopython.org/) | Biopython License / BSD-3-Clause | Used in `scripts/verify_zmsa_oracle.py` for FASTA parsing and NCBI `BLOSUM62` reference lookup. |
| [`inab/trimal`](https://github.com/inab/trimal) | GPL-3.0 | Referenced conceptually for `-gt` / `-st` / `-cons` column-trimming CLI conventions only. No trimAl source code is copied into `zmsa`. |

## Published Substitution Matrices & Scientific Algorithms

Numerical substitution matrix tables embedded in `src/alphabet.zig` represent published empirical log-odds tables from the peer-reviewed literature:

- **MIQS** (default matrix): Yamada, K. & Tomii, K. (2014). *Revisiting amino acid substitution matrices for identifying distantly related proteins.* Bioinformatics, 30(7), 1039–1040.
- **BLOSUM62**: Henikoff, S. & Henikoff, J. G. (1992). *Amino acid substitution matrices from protein blocks.* PNAS, 89(22), 10915–10919. (Distributed in the public domain by NCBI.)
- **PFASUM43**: Keul, F., Hess, M., Goesele, M., & Hamacher, K. (2017). *PFASUM: a substitution matrix from Pfam structural alignments.* BMC Bioinformatics, 18, 106. (Published as open-access CC BY 4.0.)

Core algorithmic references implemented cleanly from first principles:

- **Bit-parallel LCS**: Allison, L. & Dix, T. I. (1986). *A bit-string longest-common-subsequence algorithm.* Information Processing Letters, 23(6), 305–310; Hyyrö, H. (2004). *Bit-parallel LCS-length computation revisited.* AWOCA 2004.
- **Single-linkage Prim MST guide tree**: Prim, R. C. (1957). *Shortest connection networks and some generalizations.* Bell System Technical Journal, 36(6), 1389–1401; Deorowicz, S., Debudaj-Grabysz, A., & Gudyś, A. (2016). *FAMSA: Fast and accurate multiple sequence alignment of huge protein families.* Scientific Reports, 6, 33964; FAMSA 2 (*Nature Biotechnology*, 2026, doi:10.1038/s41587-026-03095-3).
- **UPGMA**: Sokal, R. R. & Michener, C. D. (1958). *A statistical method for evaluating systematic relationships.* University of Kansas Science Bulletin, 38, 1409–1438.
- **Affine-gap sequence/profile DP**: Gotoh, O. (1982). *An improved algorithm for matching biological sequences.* Journal of Molecular Biology, 162(3), 705–708.
- **Tree-based sequence weighting**: Gerstein, M., Sonnhammer, E. L., & Chothia, C. (1994). *Volume changes in protein evolution.* Journal of Molecular Biology, 236(4), 1067–1078.
- **Column gap/similarity trimming**: Capella-Gutiérrez, S., Silla-Martínez, J. M., & Gabaldón, T. (2009). *trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses.* Bioinformatics, 25(15), 1972–1973.

## Benchmark Test Data (Cached Locally, Not Committed)

Test datasets used by `scripts/verify_zmsa_oracle.py` are downloaded locally to `~/.cache/zmsa/` and excluded from git via `.gitignore`:

- Reviewed UniProtKB/Swiss-Prot protein families (`PF00042` globin, `PF00071` Ras, `PF00018` SH3, `PF00069` protein kinase), subject to UniProt's CC BY 4.0 license.
