#!/usr/bin/env python3
"""
Oracle comparison & benchmark harness: zmsa vs pyfamsa.

Evaluates on real reviewed UniProt/Pfam protein families cached in ~/.cache/zmsa/:
- Alignment correctness invariants (exact sequence recovery, uniform column width, ID count)
- Wall-clock speed (median of 3 runs)
- Alignment quality:
  - Sum-of-Pairs (SP) substitution score under pyfamsa.MIQS (and PFASUM43)
  - Mean pairwise sequence identity (gap-excluded)
  - Pairwise residue-column agreement (Q-score / SP-agreement) relative to pyfamsa
- MSA trimming (`zmsa trim`) & stats (`zmsa stats`) + transparent `.gz` I/O checks
"""

from __future__ import annotations

import gzip
import json
import os
import random
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from Bio import SeqIO
import pyfamsa

CACHE_DIR = Path.home() / ".cache" / "zmsa"
ZMSA_BIN = Path(__file__).resolve().parent.parent / "zig-out" / "bin" / "zmsa"


def load_fasta(path: Path) -> list[tuple[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        return [(r.id, str(r.seq).upper().replace("-", "").replace(".", "")) for r in SeqIO.parse(fh, "fasta")]


def write_fasta(records: list[tuple[str, str]], path: Path) -> None:
    with open(path, "w") as fh:
        for sid, seq in records:
            fh.write(f">{sid}\n{seq}\n")


def prepare_subsets() -> list[tuple[str, Path]]:
    """Create deterministic single-domain-length subsets from cached Pfam FASTAs."""
    specs = [
        ("globin_500", CACHE_DIR / "globin_pf00042.fasta", 500, 220),
        ("globin_1000", CACHE_DIR / "globin_pf00042.fasta", 1000, 220),
        ("ras_100", CACHE_DIR / "ras_pf00071.fasta", 100, 300),
        ("ras_500", CACHE_DIR / "ras_pf00071.fasta", 500, 300),
        ("sh3_200", CACHE_DIR / "sh3_pf00018.fasta", 200, 600),
        ("kinase_500", CACHE_DIR / "kinase_pf00069.fasta", 500, 500),
        ("kinase_1500", CACHE_DIR / "kinase_pf00069.fasta", 1500, 500),
    ]
    out: list[tuple[str, Path]] = []
    for name, src, target_n, max_len in specs:
        if not src.exists():
            print(f"[skip] missing {src}", file=sys.stderr)
            continue
        dst = CACHE_DIR / f"{name}.fasta"
        if not dst.exists():
            recs = [r for r in load_fasta(src) if 30 <= len(r[1]) <= max_len]
            recs.sort(key=lambda x: x[0])
            rng = random.Random(42)
            if len(recs) > target_n:
                recs = rng.sample(recs, target_n)
            write_fasta(recs, dst)
        out.append((name, dst))
    return out


def verify_invariants(orig: list[tuple[str, str]], aln: list[tuple[str, str]], label: str) -> None:
    assert len(aln) == len(orig), f"{label}: seq count mismatch {len(aln)} vs {len(orig)}"
    widths = {len(s) for _, s in aln}
    assert len(widths) == 1, f"{label}: non-uniform column widths {widths}"
    for (oid, oseq), (aid, aseq) in zip(orig, aln):
        assert aid == oid, f"{label}: id mismatch {aid} vs {oid}"
        stripped = aseq.replace("-", "").replace(".", "").upper()
        assert stripped == oseq, f"{label}: sequence mismatch for {oid}"


def score_matrix_dict(mat) -> dict[tuple[str, str], float]:
    alpha = mat.alphabet
    return {(a, b): float(mat[a, b]) for a in alpha for b in alpha}


def eval_alignment(
    aln: list[tuple[str, str]],
    mat_dict: dict[tuple[str, str], float],
    pair_samples: list[tuple[int, int]],
    gap_open: float = 14.85,
    gap_ext: float = 1.25,
    term_gap_open: float = 0.66,
    term_gap_ext: float = 0.66,
) -> tuple[float, float]:
    """Return (mean_sp_score_per_pair, mean_pairwise_identity) over sampled pairs.

    Uses FAMSA2 terminal-scaled affine gap costs (`term_gap_open`, `term_gap_ext`)
    outside the first/last overlapping residue pair, matching both aligners' objectives.
    """
    sp_sum = 0.0
    pid_sum = 0.0
    for i, j in pair_samples:
        sa = aln[i][1]
        sb = aln[j][1]
        # Identify first/last non-gap index for each sequence to distinguish terminal gaps.
        fa = next((k for k, c in enumerate(sa) if c != "-"), len(sa))
        la = next((k for k in range(len(sa) - 1, -1, -1) if sa[k] != "-"), -1)
        fb = next((k for k, c in enumerate(sb) if c != "-"), len(sb))
        lb = next((k for k in range(len(sb) - 1, -1, -1) if sb[k] != "-"), -1)

        matches = 0
        compared = 0
        sp = 0.0
        in_gap_a = False
        in_gap_b = False
        for col, (ca, cb) in enumerate(zip(sa, sb)):
            ga = ca == "-"
            gb = cb == "-"
            if ga and gb:
                continue
            if ga:
                is_term = col < fa or col > la
                go = term_gap_open if is_term else gap_open
                ge = term_gap_ext if is_term else gap_ext
                sp -= ge + (0.0 if in_gap_a else go)
                in_gap_a = True
                in_gap_b = False
            elif gb:
                is_term = col < fb or col > lb
                go = term_gap_open if is_term else gap_open
                ge = term_gap_ext if is_term else gap_ext
                sp -= ge + (0.0 if in_gap_b else go)
                in_gap_b = True
                in_gap_a = False
            else:
                in_gap_a = False
                in_gap_b = False
                compared += 1
                if ca == cb:
                    matches += 1
                sp += mat_dict.get((ca, cb), mat_dict.get(("X", "X"), -6.1))
        sp_sum += sp
        pid_sum += (matches / compared) if compared else 0.0
    k = len(pair_samples)
    return sp_sum / k, pid_sum / k


def residue_pair_agreement(
    ref_aln: list[tuple[str, str]],
    test_aln: list[tuple[str, str]],
    pair_samples: list[tuple[int, int]],
) -> float:
    """Fraction of residue pairs aligned in the same column in ref that remain aligned in test."""
    def residue_to_col(seq: str) -> dict[int, int]:
        pos = 0
        m: dict[int, int] = {}
        for col, c in enumerate(seq):
            if c != "-":
                m[pos] = col
                pos += 1
        return m

    agree = 0
    total = 0
    # Cache maps for sequences appearing in pair_samples.
    needed = {i for p in pair_samples for i in p}
    test_maps = {i: residue_to_col(test_aln[i][1]) for i in needed}
    for i, j in pair_samples:
        ra = ref_aln[i][1]
        rb = ref_aln[j][1]
        pa = 0
        pb = 0
        tma = test_maps[i]
        tmb = test_maps[j]
        for ca, cb in zip(ra, rb):
            ha = ca != "-"
            hb = cb != "-"
            if ha and hb:
                total += 1
                if tma[pa] == tmb[pb]:
                    agree += 1
            if ha:
                pa += 1
            if hb:
                pb += 1
    return (agree / total) if total else 0.0


def run_pyfamsa(
    records: list[tuple[str, str]],
    matrix_obj,
    refine: bool | None = None,
    threads: int = 8,
) -> tuple[list[tuple[str, str]], float]:
    seqs = [pyfamsa.Sequence(sid.encode(), seq.encode()) for sid, seq in records]
    times = []
    out = None
    for _ in range(3):
        aligner = pyfamsa.Aligner(scoring_matrix=matrix_obj, refine=refine, threads=threads)
        t0 = time.perf_counter()
        aln = aligner.align(seqs)
        t1 = time.perf_counter()
        times.append(t1 - t0)
        out = [(s.id.decode(), s.sequence.decode()) for s in aln]
    assert out is not None
    return out, statistics.median(times)


def run_zmsa(
    fasta_path: Path,
    matrix_name: str,
    refine: str = "off",
    threads: int = 8,
) -> tuple[list[tuple[str, str]], float]:
    times = []
    out_recs: list[tuple[str, str]] = []
    with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False) as tf:
        out_path = Path(tf.name)
    try:
        for _ in range(3):
            cmd = [
                str(ZMSA_BIN),
                "align",
                str(fasta_path),
                "-o",
                str(out_path),
                "--matrix",
                matrix_name,
                "--refine",
                refine,
                "-t",
                str(threads),
            ]
            t0 = time.perf_counter()
            res = subprocess.run(cmd, capture_output=True, text=True, check=True)
            t1 = time.perf_counter()
            times.append(t1 - t0)
            _ = res
        out_recs = [(r.id, str(r.seq)) for r in SeqIO.parse(out_path, "fasta")]
    finally:
        out_path.unlink(missing_ok=True)
    return out_recs, statistics.median(times)


def verify_trim_and_stats(msa_fasta: Path) -> None:
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        gz_path = td_path / "msa.fasta.gz"
        with open(msa_fasta, "rb") as src, gzip.open(gz_path, "wb") as dst:
            dst.write(src.read())

        st_plain = json.loads(subprocess.check_output([str(ZMSA_BIN), "stats", str(msa_fasta), "--json"], text=True))
        st_gz = json.loads(subprocess.check_output([str(ZMSA_BIN), "stats", str(gz_path), "--json"], text=True))
        assert st_plain == st_gz, f"stats mismatch plain vs gz: {st_plain} vs {st_gz}"
        assert 0.0 <= st_plain["gap_fraction"] <= 1.0
        assert 1.0 <= st_plain["neff"] <= st_plain["n_seqs"] + 1e-6

        out_gt50 = td_path / "trim_gt50.fasta"
        out_gt80 = td_path / "trim_gt80.fasta"
        out_cons = td_path / "trim_cons.fasta"
        subprocess.run([str(ZMSA_BIN), "trim", str(gz_path), "-gt", "0.5", "-o", str(out_gt50)], check=True)
        subprocess.run([str(ZMSA_BIN), "trim", str(gz_path), "-gt", "0.8", "-o", str(out_gt80)], check=True)
        subprocess.run([str(ZMSA_BIN), "trim", str(gz_path), "-gt", "0.99", "-cons", "50", "-o", str(out_cons)], check=True)

        def width(p: Path) -> int:
            return len(str(next(SeqIO.parse(p, "fasta")).seq))

        w0 = st_plain["n_cols"]
        w50, w80, wc = width(out_gt50), width(out_gt80), width(out_cons)
        assert w80 <= w50 <= w0, f"trim -gt monotonicity failed: {w80} <= {w50} <= {w0}"
        assert wc >= (w0 + 1) // 2, f"trim -cons 50 failed: {wc} < {w0/2}"
        print(f"[ok] trim/stats/gz: cols {w0} -> gt0.5:{w50} -> gt0.8:{w80}, cons50:{wc}, neff={st_plain['neff']:.2f}, pid={st_plain['mean_pid']:.3f}")


def main() -> None:
    if not ZMSA_BIN.exists():
        raise SystemExit(f"Missing binary: {ZMSA_BIN}. Run `zig build -Doptimize=ReleaseFast` first.")

    subsets = prepare_subsets()
    if not subsets:
        raise SystemExit("No cached datasets found in ~/.cache/zmsa/.")

    miqs_dict = score_matrix_dict(pyfamsa.MIQS)

    print("\n=== Oracle & Benchmark (MIQS, threads=8, median of 3 runs) ===")
    print(f"{'Dataset':<12} {'N':>5} {'MedL':>5} {'pyfamsa(s)':>10} {'zmsa(s)':>9} {'Speedup':>8} {'PF_SP':>9} {'Z_SP':>9} {'PF_PID':>7} {'Z_PID':>7} {'Agree':>7} {'Width_PF/Z':>11}")
    print("-" * 116)

    trim_checked = False
    for name, path in subsets:
        recs = load_fasta(path)
        med_len = int(statistics.median(len(s) for _, s in recs))

        pf_aln, pf_t = run_pyfamsa(recs, pyfamsa.MIQS, refine=False)
        zm_aln, zm_t = run_zmsa(path, "miqs", refine="off")

        verify_invariants(recs, pf_aln, f"{name}/pyfamsa")
        verify_invariants(recs, zm_aln, f"{name}/zmsa")

        n = len(recs)
        all_pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng = random.Random(123)
        pairs = all_pairs if len(all_pairs) <= 1000 else rng.sample(all_pairs, 1000)

        pf_sp, pf_pid = eval_alignment(pf_aln, miqs_dict, pairs)
        zm_sp, zm_pid = eval_alignment(zm_aln, miqs_dict, pairs)
        agree = residue_pair_agreement(pf_aln, zm_aln, pairs)

        speedup = pf_t / max(zm_t, 1e-9)
        print(
            f"{name:<12} {n:>5} {med_len:>5} {pf_t:>10.4f} {zm_t:>9.4f} {speedup:>7.2f}x "
            f"{pf_sp:>9.1f} {zm_sp:>9.1f} {pf_pid:>7.3f} {zm_pid:>7.3f} {agree:>7.3f} {len(pf_aln[0][1]):>5}/{len(zm_aln[0][1]):<5}"
        )

        if not trim_checked:
            with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False) as tf:
                tmp_msa = Path(tf.name)
            try:
                write_fasta(zm_aln, tmp_msa)
                verify_trim_and_stats(tmp_msa)
                trim_checked = True
            finally:
                tmp_msa.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
