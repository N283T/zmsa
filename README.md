# zmsa

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25595765.svg)](https://doi.org/10.5281/zenodo.25595765)

A clean-room, pure-Zig 0.17.1 **FAMSA-2–style Multiple Sequence Alignment & Trimming Engine** with **pure Lean 4 formal verification**, built on [`zbiokit-commons`](https://github.com/N283T/zbiokit-commons) (`io/seq.zig`, `io/compress.zig`, `thread.zig`, `simd.zig`).

## Features

- **Bit-parallel LCS & Guide Trees** (`src/lcs.zig`, `src/tree.zig`):
  - Single-word `u64` fast path (`len <= 64`) and arbitrary-length multi-word `[]u64` Allison-Dix / Hyyrö bit-parallel LCS with explicit carry/borrow propagation.
  - Cross-architecture SIMD-batched multi-target LCS (`BitProfile.lcsBatchWithScratch` using `@Vector(LANES, u64)`).
  - **O(N)-memory Prim MST single-linkage** guide tree (`--tree sl`, default) with zero `N × N` distance matrix allocation, persistent `zbiokit-commons.thread.Team` parallelism, and sound length-based lower-bound pruning.
  - Compact upper-triangular **UPGMA** guide tree (`--tree upgma`) and Newick export (`--tree-out`).
  - Distance metrics: `indel075_div_lcs` (default), `indel_div_lcs`, and `p_dist`.
- **SIMD Profile-Profile Affine-Gap Alignment & Iterative Refinement** (`src/profile.zig`, `src/align.zig`):
  - Precomputed emission vectors (`emit[c] = M · freq[c]`) reduce exact profile-profile substitution scoring to an `O(24)` `@Vector(8, f32)` dot product (NEON / AVX2).
  - Gotoh 3-state affine-gap DP with separate internal and terminal gap open/extend penalties, 1-byte/cell traceback, and lazy top-down column-map materialization (`O(N · W)`).
  - Matrices: **MIQS** (default), **BLOSUM62**, and **PFASUM43**.
  - Guide-tree sequence weighting (`--no-weights` to disable) and exact duplicate deduplication (`--keep-duplicates` to disable).
  - Optional split-and-realign iterative refinement (`--refine N|auto|off`, default `auto`: 50 iterations when `N <= 1000`) monotonically improving Sum-of-Pairs (SP) score.
- **MSA Trimming & Statistics** (`src/trim.zig`):
  - `zmsa trim`: `trimAl`-style `-gt` (minimum non-gap residue fraction), `-st` (minimum normalized similarity), `-cons` (minimum percentage of columns retained), and `--keep-query`.
  - `zmsa stats`: sequence count, columns, gap fraction, column depth (min/mean/max), effective sequence count `Neff`, pairwise identity (min/mean/max), Shannon entropy, and >=90% conserved columns.
  - Transparent FASTA, A3M, and Stockholm I/O with `.gz`, `.zst`, and `.lz4` input decompression via `zbiokit-commons` (and `.gz` output compression when `-o` ends in `.gz`).
- **Pure Lean 4 Formal Verification** (`proofs/LcsAndTreeSoundness.lean`):
  - Zero Mathlib dependencies, zero `sorry`, zero custom `axiom`s (`~0.5s` check via `lean`).

## Build & Verify

Requires **Zig 0.17.1** and (for proofs) **Lean 4.36.0**.

```bash
# Exact verification sequence
zig fmt --check src/ build.zig
zig build test --summary all
zig build -Dtarget=x86_64-linux-gnu
zig build -Doptimize=ReleaseFast

# Lean 4 formal proofs
lean proofs/LcsAndTreeSoundness.lean
```

## CLI Usage

```bash
# Progressive alignment (MIQS, Prim MST single-linkage, auto refinement)
./zig-out/bin/zmsa align input.fasta -o aligned.fasta
./zig-out/bin/zmsa align input.fasta.gz -o aligned.sto --format stockholm --tree upgma --refine 50 --tree-out guide.nwk --json

# Trim alignment (trimAl-style thresholds)
./zig-out/bin/zmsa trim aligned.fasta.gz -gt 0.5 -st 0.1 -cons 60 -o trimmed.fasta

# Alignment statistics (human-readable or JSON)
./zig-out/bin/zmsa stats aligned.a3m --neff-thr 0.80 --json
```

## Lean 4 Formal Verification (`proofs/LcsAndTreeSoundness.lean`)

Verified with Lean 4.36.0 (`real 0.50s`), using only standard axioms (`[propext, Quot.sound]`):

- `lcs_le_min`: `lcs a b ≤ min a.length b.length` (justifies `lcs.lcsUpperBound`).
- `lcs_symm`: `lcs a b = lcs b a`.
- `lcs_mono_cons_left`, `lcs_mono_cons_right`: prepending characters never decreases LCS.
- `lcs_optimal`: any common subsequence `s` satisfies `s.length ≤ lcs a b`.
- `lcs_eq_len_of_subseq`: if `a` is a subsequence of `b`, then `lcs a b = a.length`.
- `indel_pruning_sound`, `pdist_num_pruning_sound`: length-based neighbor-pruning lower bounds never discard closer neighbors.
- `indel_div_lcs_pruning_sound`: exact cross-multiplied lower-bound soundness for `indel / lcs` without floating-point rounding.
- `mst_cut_exchange_le`, `prim_cut_safety`: cut-property edge-exchange optimality for Prim MST.
- `affineGapCost_subadditive`, `affineGapCost_strict_merge`: subadditivity and strict merge optimality of affine gap penalties (`g > 0`).

## Oracle & Benchmark vs `pyfamsa`

Run with:

```bash
uv run --with pyfamsa --with biopython python3 scripts/verify_zmsa_oracle.py
```

Measured on Apple M5 Ultra (macOS ARM64, `ReleaseFast`, `MIQS`, `refine=off`, median of 3 runs) on reviewed UniProtKB/Swiss-Prot families cached in `~/.cache/zmsa/`:

### Alignment Quality (`threads=8`)

| Dataset | N | MedL | PF SP (term-scaled) | zmsa SP (term-scaled) | PF PID | zmsa PID | Residue-Pair Agree | Width (PF / zmsa) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `globin_500` | 500 | 146 | 215.2 | 208.1 | 0.357 | 0.360 | **0.924** | 282 / 232 |
| `globin_1000` | 1000 | 146 | 239.9 | 230.1 | 0.378 | 0.380 | **0.907** | 299 / 278 |
| `ras_100` | 100 | 210 | 152.5 | **155.7** | 0.298 | 0.300 | **0.858** | 536 / 442 |
| `ras_500` | 500 | 208 | 142.4 | 67.5 | 0.309 | 0.316 | **0.816** | 765 / 520 |
| `sh3_200` | 200 | 389 | -563.7 | **-439.1** | 0.149 | 0.150 | 0.156 | 1513 / 822 |
| `kinase_500` | 500 | 385 | -201.7 | -243.3 | 0.242 | 0.248 | 0.639 | 2302 / 1227 |
| `kinase_1500` | 1299 | 387 | -231.2 | -355.5 | 0.245 | 0.254 | 0.607 | 3503 / 1398 |

### Runtime Scaling: `pyfamsa` vs `zmsa` (1 / 8 / auto threads)

| Dataset | `pyfamsa` (1t / 8t / auto) | `zmsa` (1t / 8t / auto) | Speedup @1t | Speedup @8t |
| --- | ---: | ---: | ---: | ---: |
| `globin_500` | 0.069 / 0.025 / 0.937 s | 0.091 / 0.049 / 0.049 s | 0.76x | 0.51x |
| `globin_1000` | 0.149 / 0.042 / 0.189 s | 0.271 / 0.106 / 0.093 s | 0.55x | 0.39x |
| `ras_100` | 0.036 / 0.024 / 0.158 s | 0.024 / 0.024 / 0.024 s | **1.52x** | **1.01x** |
| `ras_500` | 0.144 / 0.057 / 0.220 s | 0.148 / 0.092 / 0.094 s | 0.97x | 0.61x |
| `sh3_200` | 0.240 / 0.119 / 0.231 s | 0.170 / 0.158 / 0.168 s | **1.41x** | 0.75x |
| `kinase_500` | 0.677 / 0.326 / 2.006 s | 0.585 / 0.434 / 0.425 s | **1.16x** | 0.75x |
| `kinase_1500` | 1.945 / 0.788 / 7.327 s | 2.453 / 1.216 / 1.090 s | 0.79x | 0.65x |

### Honest Caveats & Limitations

- **Thread-count confounder**: On this 30-core M5 Ultra, `pyfamsa`'s default `threads=0` (30 threads) exhibits severe contention (e.g., 7.33 s vs 0.79 s at 8 threads on `kinase_1500`, and 0.94 s vs 0.025 s on `globin_500`). Thread-matched (`1t` and `8t`) comparisons are reported above for fairness; `zmsa`'s persistent `Team` avoids this oversubscription regression.
- **Parallelism scope**: Only Prim MST guide-tree construction is currently multi-threaded; progressive profile-profile Gotoh DP and iterative refinement run single-threaded, and `lcsBatchWithScratch` is unit-tested but not yet wired into Prim MST. Parallelizing independent guide-tree subtrees and adding banded DP are the primary remaining speed opportunities.
- **Multi-domain agreement**: On full-length multi-domain proteins containing a short conserved domain (e.g., `sh3_200`, ~60 aa SH3 domain inside 100–600 aa proteins), flanking non-homologous regions cause low residue-pair agreement (`0.156`) despite comparable pairwise identity (`0.150` vs `0.149`) and tighter alignment width (`822` vs `1513`).
- **Refinement SP proxy**: `sumOfPairsScore` evaluates exact column-histogram substitution SP in `O(W · 24^2)` and a column-wise internal affine-gap proxy; terminal gaps are not penalized in the refinement objective. On `ras_500` with `--refine 25`, SP rose from `13,681,580` to `14,176,759` (5/25 accepted, +0.06 s).
- **Lean proof scope**: `proofs/LcsAndTreeSoundness.lean` formally proves properties of the recursive LCS specification, length-based neighbor-pruning bounds, MST cut-property edge exchange, and affine-gap subadditivity; it does not formally verify bit-parallel `u64` borrow propagation or floating-point rounding in `f32`/`f64` code (those are tested empirically in `zig build test`).

## License

MIT License — see [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
