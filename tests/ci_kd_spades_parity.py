#!/usr/bin/env python3
"""Differential parity and portability test suite for kd-spades (AkitaAsm)."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import random
import subprocess
import tempfile
from pathlib import Path


def read_fasta_records(path: Path) -> list[tuple[str, str]]:
    recs: list[tuple[str, str]] = []
    name: str | None = None
    chunks: list[str] = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(chunks).upper()))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        recs.append((name, "".join(chunks).upper()))
    return recs


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def canonical_contigs(path: Path) -> list[str]:
    seqs = []
    for _, seq in read_fasta_records(path):
        rc = revcomp(seq)
        seqs.append(seq if seq <= rc else rc)
    seqs.sort()
    return seqs


def make_synthetic_genome(length: int = 40_000, seed: int = 88) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def simulate_paired_reads(
    genome_seq: str,
    r1_path: Path,
    r2_path: Path,
    coverage: int = 30,
    read_len: int = 125,
    insert_len: int = 300,
    seed: int = 404,
) -> int:
    rng = random.Random(seed)
    n = len(genome_seq)
    n_pairs = max(100, int((n * coverage) / (2 * read_len)))
    qual = "I" * read_len
    bases = "ACGT"
    with gzip.open(r1_path, "wt", encoding="utf-8") as f1, gzip.open(r2_path, "wt", encoding="utf-8") as f2:
        for i in range(n_pairs):
            start = rng.randint(0, n - insert_len - 1)
            frag = genome_seq[start : start + insert_len]
            s1 = list(frag[:read_len])
            s2 = list(revcomp(frag[-read_len:]))
            if rng.random() < 0.2:
                p = rng.randint(0, read_len - 1)
                s1[p] = bases[(bases.index(s1[p]) + 1) % 4] if s1[p] in bases else "A"
            if rng.random() < 0.2:
                p = rng.randint(0, read_len - 1)
                s2[p] = bases[(bases.index(s2[p]) + 1) % 4] if s2[p] in bases else "C"
            f1.write(f"@sppair_{i}/1\n{''.join(s1)}\n+\n{qual}\n")
            f2.write(f"@sppair_{i}/2\n{''.join(s2)}\n+\n{qual}\n")
    return n_pairs


def run_cmd(cmd: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed ({proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout[-1500:]}\nSTDERR:\n{proc.stderr[-1500:]}"
        )
    return proc


def main() -> int:
    parser = argparse.ArgumentParser(description="Parity and portability test for kd-spades.")
    parser.add_argument("--dist-dir", type=Path, required=True, help="SPAdes dist prefix (contains bin/kd-spades)")
    parser.add_argument("--stock-spades", type=Path, default=None, help="Optional stock spades.py path")
    parser.add_argument("--genome", type=Path, default=None, help="Optional bacterial FASTA")
    parser.add_argument("--max-bp", type=int, default=60_000)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--json-out", type=Path, default=None)
    args = parser.parse_args()

    kd_bin = args.dist_dir / "bin" / "kd-spades"
    if not kd_bin.exists():
        kd_bin = args.dist_dir / "kd-spades"
    if not kd_bin.exists():
        raise FileNotFoundError(f"Missing kd-spades executable under {args.dist_dir}")

    # 1. Verify --doctor and --version
    doc_proc = run_cmd([str(kd_bin), "--doctor-json"])
    doc = json.loads(doc_proc.stdout)
    assert doc["all_binaries_ok"] is True, f"--doctor failed: {doc}"
    ver_proc = run_cmd([str(kd_bin), "--version"])
    assert "kd-spades" in ver_proc.stdout

    with tempfile.TemporaryDirectory(prefix="kd_spades_parity_") as tmp:
        work = Path(tmp)

        # 2. Verify built-in SPAdes --test passes cleanly under --memory-budget 4G
        # (SPAdes --test forbids -o and always outputs to ./spades_test in cwd)
        test_out = work / "spades_test"
        t_proc = run_cmd([str(kd_bin), "--memory-budget", "4G", "--test", "-t", str(args.threads)], cwd=work)
        assert "[kd-spades] advisory budget=" in t_proc.stderr
        assert (test_out / "contigs.fasta").is_file()
        test_contigs = canonical_contigs(test_out / "contigs.fasta")
        assert len(test_contigs) >= 1 and sum(len(s) for s in test_contigs) >= 900

        # 3. Bacterial paired-end short-read assembly
        if args.genome and args.genome.exists():
            genome_seq = read_fasta_records(args.genome)[0][1][: args.max_bp]
            fixture_label = f"{args.genome.name}[:{len(genome_seq)}bp]"
        else:
            genome_seq = make_synthetic_genome(length=min(40_000, args.max_bp))
            fixture_label = f"synthetic_{len(genome_seq)}bp"

        r1 = work / "reads_R1.fastq.gz"
        r2 = work / "reads_R2.fastq.gz"
        n_pairs = simulate_paired_reads(genome_seq, r1, r2, coverage=30)

        # Deterministic 1-thread run (--only-assembler -k 21,33,55 for fast deterministic graph assembly)
        kd_asm_1t = work / "kd_asm_1t"
        run_cmd(
            [
                str(kd_bin),
                "--memory-budget",
                "4G",
                "-1",
                str(r1),
                "-2",
                str(r2),
                "--only-assembler",
                "-k",
                "21,33,55",
                "-t",
                "1",
                "-o",
                str(kd_asm_1t),
            ]
        )
        kd_contigs = canonical_contigs(kd_asm_1t / "contigs.fasta")
        kd_scaffolds = canonical_contigs(kd_asm_1t / "scaffolds.fasta")
        kd_bp = sum(len(s) for s in kd_contigs)
        assert len(kd_contigs) >= 1 and kd_bp >= int(len(genome_seq) * 0.98), (
            f"Unexpectedly short SPAdes assembly: {len(kd_contigs)} contigs, {kd_bp} bp vs {len(genome_seq)} bp"
        )

        # Also test multi-threaded OpenMP run (-t args.threads)
        kd_asm_mt = work / "kd_asm_mt"
        run_cmd(
            [
                str(kd_bin),
                "--memory-budget",
                "4G",
                "-1",
                str(r1),
                "-2",
                str(r2),
                "--only-assembler",
                "-k",
                "21,33,55",
                "-t",
                str(args.threads),
                "-o",
                str(kd_asm_mt),
            ]
        )
        mt_contigs = canonical_contigs(kd_asm_mt / "contigs.fasta")
        assert sum(len(s) for s in mt_contigs) >= int(len(genome_seq) * 0.98)

        stock_compared = False
        stock_contig_diffs = 0
        stock_scaffold_diffs = 0
        if args.stock_spades is not None and args.stock_spades.exists():
            stock_compared = True
            st_asm = work / "stock_asm_1t"
            run_cmd(
                [
                    "python3",
                    str(args.stock_spades),
                    "-1",
                    str(r1),
                    "-2",
                    str(r2),
                    "--only-assembler",
                    "-k",
                    "21,33,55",
                    "-t",
                    "1",
                    "-m",
                    "3",
                    "-o",
                    str(st_asm),
                ]
            )
            st_contigs = canonical_contigs(st_asm / "contigs.fasta")
            st_scaffolds = canonical_contigs(st_asm / "scaffolds.fasta")
            if st_contigs != kd_contigs:
                stock_contig_diffs = abs(len(st_contigs) - len(kd_contigs)) + sum(
                    1 for a, b in zip(st_contigs, kd_contigs) if a != b
                )
            if st_scaffolds != kd_scaffolds:
                stock_scaffold_diffs = abs(len(st_scaffolds) - len(kd_scaffolds)) + sum(
                    1 for a, b in zip(st_scaffolds, kd_scaffolds) if a != b
                )
            assert stock_contig_diffs == 0 and stock_scaffold_diffs == 0, (
                f"Parity diff vs stock SPAdes: contigs={stock_contig_diffs}, scaffolds={stock_scaffold_diffs}"
            )

        summary = {
            "status": "PASS",
            "fixture": fixture_label,
            "genome_bp": len(genome_seq),
            "read_pairs": n_pairs,
            "builtin_test_contigs": len(test_contigs),
            "builtin_test_bp": sum(len(s) for s in test_contigs),
            "num_contigs": len(kd_contigs),
            "assembled_bp": kd_bp,
            "longest_contig_bp": max(len(s) for s in kd_contigs),
            "contigs_sha256": hashlib.sha256("\n".join(kd_contigs).encode()).hexdigest(),
            "stock_compared": stock_compared,
            "stock_contig_diffs": stock_contig_diffs,
            "stock_scaffold_diffs": stock_scaffold_diffs,
            "doctor": doc,
        }
        print(json.dumps(summary, indent=2))
        if args.json_out:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
