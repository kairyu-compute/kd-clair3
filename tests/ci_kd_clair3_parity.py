#!/usr/bin/env python3
"""Differential C-helper parity, realigner SIMD parity, and CLI/dry-run verification for kd-clair3."""

from __future__ import annotations

import argparse
import ctypes
import importlib
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


class StructPointer(ctypes.Structure):
    _fields_ = [
        ("position", ctypes.c_int * 1000),
        ("cigar_string", ctypes.c_char_p * 1000),
    ]


class DBGPointer(ctypes.Structure):
    _fields_ = [
        ("consensus_size", ctypes.c_int),
        ("consensus", ctypes.c_char_p * 200),
    ]


def _find_samtools() -> str:
    for cand in ("kd-samtools", "samtools"):
        found = shutil.which(cand)
        if found:
            return found
    sibling = REPO_ROOT.parent.parent / "colliebam" / "dist" / "kd-samtools"
    if sibling.is_file():
        return str(sibling)
    raise RuntimeError("samtools or kd-samtools is required to run parity fixtures")


def _build_synthetic_bam(root: Path, samtools: str) -> tuple[Path, Path, list[int]]:
    """Create a rich synthetic indexed FASTA + BAM with SNPs, short/long indels, N bases, clips, and mv tags."""
    rng = random.Random(20261130)
    bases = "ACGT"
    seq_chars = [rng.choice(bases) for _ in range(6000)]
    # Embed an N tract to verify ambiguous reference handling.
    for p in range(2500, 2520):
        seq_chars[p] = "N"
    ref_seq = "".join(seq_chars)

    ref_fa = root / "synthetic.fa"
    lines = [">chrSim"] + [ref_seq[i : i + 80] for i in range(0, len(ref_seq), 80)]
    ref_fa.write_text("\n".join(lines) + "\n", encoding="utf-8")
    subprocess.run([samtools, "faidx", str(ref_fa)], check=True)

    def _mutate(base: str) -> str:
        return {"A": "C", "C": "G", "G": "T", "T": "A"}.get(base, "A")

    def _mv_tag(read_len: int) -> str:
        moves = [5]
        for i in range(read_len):
            dwell = 1 + (i % 5)
            moves.append(1)
            moves.extend([0] * (dwell - 1))
        return "mv:B:c," + ",".join(str(x) for x in moves)

    sam_lines = [
        "@HD\tVN:1.6\tSO:coordinate",
        f"@SQ\tSN:chrSim\tLN:{len(ref_seq)}",
    ]

    records: list[tuple[int, int, str, str, str, str]] = []

    def add_read(pos_1based: int, flag: int, cigar: str, seq: str, extra: str = "") -> None:
        qual = "I" * len(seq)
        records.append((pos_1based, flag, cigar, seq, qual, extra))

    # 1. Background 20x tiling reads across 1..5500 with SNP at 500, 3bp ins at 900, 4bp del at 1400,
    #    70bp long deletion at 1900, and 300bp (>256 stack buffer) insertion at 3200.
    for idx in range(24):
        flag = 16 if idx % 2 == 1 else 0
        # Window covering 300..1100 (SNP at 500 0-based -> 501 1-based, 3bp ins after 900)
        start = 300 + (idx % 10)
        frag = list(ref_seq[start : start + 750])
        if idx < 12:
            frag[500 - start] = _mutate(frag[500 - start])
        # Build read with 3bp insertion after pos 900 for half the reads
        if idx < 10:
            left = "".join(frag[: 900 - start + 1])
            right = "".join(frag[900 - start + 1 :])
            seq = left + "ACG" + right
            cigar = f"{len(left)}M3I{len(right)}M"
        else:
            seq = "".join(frag)
            cigar = f"{len(seq)}M"
        add_read(start + 1, flag, cigar, seq, _mv_tag(len(seq)))

        # Window covering 1200..2200 (4bp del at 1400, 70bp del at 1900)
        start2 = 1200 + (idx % 10)
        if idx < 10:
            # 4bp del after 1400
            l1 = 1400 - start2 + 1
            l2 = 1900 - (1400 + 5) + 1
            l3 = 200
            seq2 = ref_seq[start2 : start2 + l1] + ref_seq[1405 : 1405 + l2] + ref_seq[1971 : 1971 + l3]
            cigar2 = f"{l1}M4D{l2}M70D{l3}M"
        elif idx < 14:
            # Clipped right after deletion anchor 1900
            l1 = 1902 - start2
            seq2 = ref_seq[start2 : start2 + l1] + "A" * 30
            cigar2 = f"{l1}M30S"
        else:
            seq2 = ref_seq[start2 : start2 + 1000]
            cigar2 = f"{len(seq2)}M"
        add_read(start2 + 1, flag, cigar2, seq2, _mv_tag(len(seq2)))

        # Window covering 3000..3600 with 300bp insertion at 3200 (>256 stack threshold) + ambiguous N base
        start3 = 3000 + (idx % 5)
        if idx < 8:
            l1 = 3200 - start3 + 1
            r1 = 250
            ins_long = ("ACGT" * 75)  # 300 bp
            seq3 = ref_seq[start3 : start3 + l1] + ins_long + ref_seq[3201 : 3201 + r1]
            cigar3 = f"{l1}M300I{r1}M"
        else:
            frag3 = list(ref_seq[start3 : start3 + 500])
            if idx == 8:
                frag3[10] = "N"
            seq3 = "".join(frag3)
            cigar3 = f"{len(seq3)}M"
        add_read(start3 + 1, flag, cigar3, seq3, _mv_tag(len(seq3)))

        # Mixed CIGAR ops (S, M, I, =, D, X, N, M, S) around 4200
        if idx < 6:
            s4 = 4150
            seq4 = "TT" + ref_seq[s4 : s4 + 50] + "GG" + ref_seq[s4 + 50 : s4 + 70] + _mutate(ref_seq[s4 + 73]) + ref_seq[s4 + 80 : s4 + 130] + "CC"
            cigar4 = "2S50M2I20=3D1X6N50M2S"
            add_read(s4 + 1, flag, cigar4, seq4, _mv_tag(len(seq4)))

    records.sort(key=lambda r: r[0])
    for i, (pos1, flag, cigar, seq, qual, extra) in enumerate(records):
        cols = [f"r{i}", str(flag), "chrSim", str(pos1), "60", cigar, "*", "0", "0", seq, qual]
        if extra:
            cols.append(extra)
        sam_lines.append("\t".join(cols))

    sam_path = root / "synthetic.sam"
    bam_path = root / "synthetic.bam"
    sam_path.write_text("\n".join(sam_lines) + "\n", encoding="utf-8")
    subprocess.run([samtools, "view", "-bS", "-o", str(bam_path), str(sam_path)], check=True)
    subprocess.run([samtools, "index", str(bam_path)], check=True)
    sam_path.unlink()

    candidates = [500, 900, 1400, 1900, 3200, 4200]
    return bam_path, ref_fa, candidates


def _run_pileup(mod, bam: Path, ref: Path, region: str, *, gvcf: bool, call_snp_only: bool, call_ht: bool):
    ffi, lib = mod.ffi, mod.lib
    fset = lib.create_bam_fset(str(bam).encode(), str(ref).encode())
    assert fset != ffi.NULL, f"create_bam_fset failed on {bam}"
    plp = lib.calculate_clair3_pileup(
        region.encode(),
        fset,
        str(ref).encode(),
        2,
        0.08,
        0.15,
        5,
        50,
        call_snp_only,
        144,
        gvcf,
        call_ht,
    )
    try:
        n_cols = int(plp.n_cols)
        featlen = int(lib.featlenclair3)
        matrix = np.frombuffer(ffi.buffer(plp.matrix, n_cols * featlen * 4), dtype=np.int32).reshape(n_cols, featlen).copy()
        major = np.frombuffer(ffi.buffer(plp.major, n_cols * ffi.sizeof("size_t")), dtype=np.uintp).copy()
        minor = np.frombuffer(ffi.buffer(plp.minor, n_cols * ffi.sizeof("size_t")), dtype=np.uintp).copy()
        alt_info = [ffi.string(plp.all_alt_info[i]) for i in range(int(plp.candidates_num))]
        pos_ref = None
        pos_tot = None
        if gvcf:
            buf_cols = int(plp.buffer_cols)
            pos_ref = np.frombuffer(ffi.buffer(plp.pos_ref_count, buf_cols * ffi.sizeof("size_t")), dtype=np.uintp).copy()
            pos_tot = np.frombuffer(ffi.buffer(plp.pos_total_count, buf_cols * ffi.sizeof("size_t")), dtype=np.uintp).copy()
        return matrix, major, minor, alt_info, pos_ref, pos_tot
    finally:
        lib.destroy_plp_data(plp, gvcf)
        lib.destroy_bam_fset(fset)


def _reset_c_srand(seed: int = 1) -> None:
    """Reset libc srand() so in-process full-alignment depth subsampling is identical across stock vs kd-clair3."""
    if sys.platform == "darwin":
        libc = ctypes.CDLL("/usr/lib/libSystem.B.dylib")
    else:
        libc = ctypes.CDLL("libc.so.6")
    libc.srand.argtypes = [ctypes.c_uint]
    libc.srand(seed)


def _run_full_alignment(
    mod,
    bam: Path,
    ref: Path,
    region: str,
    candidates: list[int],
    *,
    dwell: bool,
    var_matrix: bool,
    phased_snps: list[tuple[int, str, str, int, int]] | None = None,
):
    _reset_c_srand(1)
    ffi, lib = mod.ffi, mod.lib
    depth = 30
    channels = 9 if dwell else 8
    need_hap = bool(phased_snps)
    variant_objs = []
    if phased_snps:
        for pos, ref_b, alt_b, gt, ps in phased_snps:
            v = ffi.new("struct Variant *")
            v.position = pos
            v.ref_base = ref_b.encode("ascii")
            v.alt_base = alt_b.encode("ascii")
            v.genotype = gt
            v.phase_set = ps
            variant_objs.append(v)
        variants_arr = ffi.new("struct Variant *[]", variant_objs)
    else:
        variants_arr = ffi.new("struct Variant *[]", 0)
    fa = lib.calculate_clair3_full_alignment(
        region.encode(),
        str(bam).encode(),
        str(ref).encode(),
        variants_arr,
        len(variant_objs),
        ffi.new("size_t[]", candidates),
        len(candidates),
        need_hap,
        5,
        0,
        depth,
        50,
        dwell,
        var_matrix,
    )
    try:
        n = len(candidates)
        tensor = np.frombuffer(ffi.buffer(fa.matrix, n * depth * 33 * channels), dtype=np.int8).reshape(n, depth, 33, channels).copy()
        alleles = [ffi.string(fa.all_alt_info[i]) for i in range(n)]
        hp = None
        allele_mat = None
        if var_matrix and fa.has_variant_matrix:
            hp = np.frombuffer(ffi.buffer(fa.hp_labels, n * depth), dtype=np.int8).reshape(n, depth).copy()
            allele_mat = np.frombuffer(ffi.buffer(fa.allele_matrix, n * depth * 64), dtype=np.int8).reshape(n, depth, 64).copy()
        return tensor, alleles, hp, allele_mat
    finally:
        lib.destroy_fa_data(fa)


def compare_pileup(label: str, stock_mod, kd_mod, bam: Path, ref: Path, region: str, *, gvcf: bool, call_snp_only: bool, call_ht: bool) -> dict:
    s_mat, s_maj, s_min, s_alt, s_ref, s_tot = _run_pileup(
        stock_mod, bam, ref, region, gvcf=gvcf, call_snp_only=call_snp_only, call_ht=call_ht
    )
    k_mat, k_maj, k_min, k_alt, k_ref, k_tot = _run_pileup(
        kd_mod, bam, ref, region, gvcf=gvcf, call_snp_only=call_snp_only, call_ht=call_ht
    )
    assert s_mat.shape == k_mat.shape, f"{label}: matrix shape mismatch {s_mat.shape} vs {k_mat.shape}"
    assert np.array_equal(s_mat, k_mat), f"{label}: pileup matrix diff!"
    assert np.array_equal(s_maj, k_maj), f"{label}: major position diff!"
    assert np.array_equal(s_min, k_min), f"{label}: minor position diff!"
    assert s_alt == k_alt, f"{label}: alt_info candidate diff ({len(s_alt)} vs {len(k_alt)})!"
    if gvcf:
        assert np.array_equal(s_ref, k_ref), f"{label}: gvcf pos_ref_count diff!"
        assert np.array_equal(s_tot, k_tot), f"{label}: gvcf pos_total_count diff!"
    return {"label": label, "n_cols": int(s_mat.shape[0]), "candidates": len(s_alt), "diffs": 0}


def compare_full_alignment(
    label: str,
    stock_mod,
    kd_mod,
    bam: Path,
    ref: Path,
    region: str,
    candidates: list[int],
    *,
    dwell: bool,
    var_matrix: bool,
    phased_snps: list[tuple[int, str, str, int, int]] | None = None,
) -> dict:
    s_t, s_a, s_hp, s_am = _run_full_alignment(
        stock_mod, bam, ref, region, candidates, dwell=dwell, var_matrix=var_matrix, phased_snps=phased_snps
    )
    k_t, k_a, k_hp, k_am = _run_full_alignment(
        kd_mod, bam, ref, region, candidates, dwell=dwell, var_matrix=var_matrix, phased_snps=phased_snps
    )
    assert np.array_equal(s_t, k_t), f"{label}: full_alignment tensor diff!"
    assert s_a == k_a, f"{label}: full_alignment allele string diff!"
    if var_matrix and phased_snps:
        assert s_hp is not None and k_hp is not None and np.array_equal(s_hp, k_hp), f"{label}: hp_labels diff!"
        assert s_am is not None and k_am is not None and np.array_equal(s_am, k_am), f"{label}: allele_matrix diff!"
    else:
        assert s_hp is None and k_hp is None, f"{label}: unexpected hp_labels allocation mismatch!"
    return {"label": label, "candidates": len(candidates), "tensor_shape": list(s_t.shape), "diffs": 0}


def verify_realigner_simd(realigner_path: Path, dbg_path: Path | None) -> dict:
    """Verify ARM64 NEON / x86_64 SSE2 SSW realigner produces exact expected alignments and frees cleanly."""
    lib = ctypes.CDLL(str(realigner_path))
    assert hasattr(lib, "realign_reads"), "realigner missing realign_reads"
    assert hasattr(lib, "free_memory"), "realigner missing exported free_memory"

    # Reference with 20bp prefix + 60bp center + 20bp suffix = 100bp
    prefix = "ACGTACGTACGTACGTACGT"
    center_ref = "TTGGAACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTT"
    suffix = "TGCATGCATGCATGCATGCA"
    reference = prefix + center_ref + suffix
    # Candidate haplotype carrying a 4bp deletion inside center_ref
    hap_del = prefix + center_ref[:25] + center_ref[29:] + suffix
    # Candidate haplotype carrying a 3bp insertion inside center_ref
    hap_ins = prefix + center_ref[:30] + "CCC" + center_ref[30:] + suffix
    haplotypes = f"{reference} {hap_del} {hap_ins}"

    reads = [
        (1000, f"{len(reference)}M", reference),
        (1000, f"{len(hap_del)}M", hap_del),
        (1000, f"{len(hap_ins)}M", hap_ins),
    ]
    n = len(reads)
    seq_arr = (ctypes.c_char_p * n)(*[r[2].encode() for r in reads])
    pos_arr = (ctypes.c_int * n)(*[r[0] for r in reads])
    cig_arr = (ctypes.c_char_p * n)(*[r[1].encode() for r in reads])

    lib.realign_reads.restype = ctypes.POINTER(StructPointer)
    lib.realign_reads.argtypes = [
        ctypes.c_char_p * n,
        ctypes.c_int * n,
        ctypes.c_char_p * n,
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
    ]
    lib.free_memory.restype = None
    lib.free_memory.argtypes = [ctypes.POINTER(StructPointer), ctypes.c_int]

    res = lib.realign_reads(
        seq_arr,
        pos_arr,
        cig_arr,
        reference.encode(),
        haplotypes.encode(),
        1000,
        len(prefix),
        len(suffix),
        n,
    )
    positions = [int(res.contents.position[i]) for i in range(n)]
    cigars = [res.contents.cigar_string[i].decode() for i in range(n)]
    lib.free_memory(res, n)

    # Golden assertions: realigner.cpp encodes ALIGNMENT_MATCH as 'X' (RealignReads.py maps X->M).
    # Exact expected alignments match identically across ARM64 NEON and x86_64 SSE2.
    assert positions == [1000, 1000, 1000], f"Unexpected realigned positions: {positions}"
    assert cigars == ["100X", "45X4D51X", "50X3I50X"], f"Unexpected realigned cigars: {cigars}"

    dbg_checked = False
    if dbg_path is not None and dbg_path.is_file():
        dbg = ctypes.CDLL(str(dbg_path))
        assert hasattr(dbg, "get_consensus"), "debruijn_graph missing get_consensus"
        assert hasattr(dbg, "free_memory"), "debruijn_graph missing exported free_memory"
        dbg_checked = True

    return {
        "positions": positions,
        "cigars": cigars,
        "debruijn_graph_checked": dbg_checked,
        "diffs": 0,
    }


def verify_cli_and_modules(kd_cli: Path, synth_bam: Path, synth_ref: Path, tmp_dir: Path) -> list[dict]:
    """Verify Python module imports, run_clair3.sh, --doctor, --memory-budget, and CheckEnvs."""
    checks: list[dict] = []

    # 1. Core Python module imports (must work cleanly on Python 3.10 - 3.14 without distutils)
    modules = [
        "shared.version",
        "shared.utils",
        "shared.param_p",
        "shared.param_f",
        "shared.interval_tree",
        "preprocess.CheckEnvs",
        "preprocess.CreateTensorPileupFromCffi",
        "preprocess.CreateTensorFullAlignmentFromCffi",
        "preprocess.CreateTensorFullAlignmentFromCffiWithDwell",
        "preprocess.SelectCandidates",
        "preprocess.SelectHetSnp",
        "preprocess.MergeVcf",
        "preprocess.SortVcf",
        "preprocess.utils",
        "clair3",
        "kd_clair3.cli",
        "kd_clair3.budget",
        "kd_clair3.doctor",
    ]
    for mod_name in modules:
        importlib.import_module(mod_name)
    checks.append({"check": "module_imports", "count": len(modules), "status": "pass"})

    # 2. --version and --help and run_clair3.sh --version
    v_proc = subprocess.run([str(kd_cli), "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
    assert "kd-clair3 0.1.0rc1" in v_proc.stdout and "v2.0.6" in v_proc.stdout and "aa4bb3773a54fe1e2ddad5b210dfe92f14945635" in v_proc.stdout
    h_proc = subprocess.run([str(kd_cli), "--help"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
    assert "--doctor" in h_proc.stdout and "--memory-budget" in h_proc.stdout
    sh_proc = subprocess.run([str(REPO_ROOT / "run_clair3.sh"), "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
    assert "Clair3 v2.0.6" in sh_proc.stdout
    checks.append({"check": "version_and_help", "status": "pass"})

    # 3. --doctor (--json + text)
    doc_proc = subprocess.run([str(kd_cli), "--doctor", "--json"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
    doc = json.loads(doc_proc.stdout)
    assert doc["status"] == "ok", f"Doctor degraded: {doc}"
    assert doc["native_helpers"]["libclair3"]["loaded"] is True
    assert doc["native_helpers"]["realigner"]["loaded"] is True
    assert doc["models"]["bundled"] is False
    checks.append({"check": "doctor", "status": "pass", "arch": doc["host"]["arch"]})

    # 4. --memory-budget advisory capping + stderr logging + explicit user overrides + invalid budget rejection
    for budget, exp_t, exp_c in (("2G", "1", "1000000"), ("4G", "2", "2000000"), ("8G", "4", "3000000")):
        p = subprocess.run(
            [
                str(kd_cli),
                "--memory-budget",
                budget,
                "--dry-run",
                "-b",
                str(synth_bam),
                "-f",
                str(synth_ref),
                "-m",
                str(tmp_dir / "model"),
                "-p",
                "ont",
                "-o",
                str(tmp_dir / f"out_{budget}"),
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=True,
        )
        assert "[kd-clair3][memory-budget]" in p.stderr
        assert f"--chunk_size {exp_c}" in p.stdout, f"Budget {budget} expected chunk_size {exp_c}: {p.stdout}"
        # Effective threads is min(cpu_count, exp_t)
        expected_threads = str(min(os.cpu_count() or 1, int(exp_t)))
        assert f"--threads {expected_threads}" in p.stdout, f"Budget {budget} expected threads {expected_threads}: {p.stdout}"

    # Explicit user overrides must be preserved verbatim
    p_ovr = subprocess.run(
        [
            str(kd_cli),
            "--memory-budget=2G",
            "--dry-run",
            "-t",
            "6",
            "--chunk_size",
            "2500000",
            "-b",
            str(synth_bam),
            "-f",
            str(synth_ref),
            "-m",
            str(tmp_dir / "model"),
            "-p",
            "ont",
            "-o",
            str(tmp_dir / "out_ovr"),
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=True,
    )
    assert "user_override" in p_ovr.stderr
    assert "-t 6" in p_ovr.stdout and "--chunk_size 2500000" in p_ovr.stdout
    assert "--threads 1" not in p_ovr.stdout

    # Invalid budgets must exit non-zero
    for bad in ("0", "-4G", "10M", "not_a_size", "4XB"):
        p_bad = subprocess.run(
            [str(kd_cli), "--memory-budget", bad, "--dry-run"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        assert p_bad.returncode != 0, f"Invalid budget '{bad}' unexpectedly succeeded"
    checks.append({"check": "memory_budget", "status": "pass"})

    # 5. Upstream gVCF likelihood cache unittest
    gvcf_test = subprocess.run(
        [sys.executable, "-m", "unittest", "tests.test_gvcf_likelihood_cache"],
        cwd=str(REPO_ROOT),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=True,
    )
    assert "OK" in gvcf_test.stderr
    checks.append({"check": "gvcf_likelihood_cache_unittest", "status": "pass"})

    # 6. CheckEnvs end-to-end validation of BAM/FASTA contigs and chunks (using LooseVersion fallback)
    ce_out = tmp_dir / "checkenvs_out"
    ce_tmp = ce_out / "tmp"
    ce_tmp.mkdir(parents=True, exist_ok=True)
    (ce_tmp / "CMD").write_text("kd-clair3 dry-run\n", encoding="utf-8")
    env = os.environ.copy()
    env["PYTHONPATH"] = str(REPO_ROOT)
    # Use CheckEnvs.check_contig_in_bam and LooseVersion directly to avoid requiring pypy3 on minimal hosts
    from preprocess import CheckEnvs

    assert CheckEnvs.LooseVersion("3.14.7") >= CheckEnvs.LooseVersion("3.10.0")
    assert CheckEnvs.LooseVersion("1.25") >= CheckEnvs.LooseVersion("1.15.1")
    ctgs, found = CheckEnvs.check_contig_in_bam(str(synth_bam), ["chrSim"], _find_samtools())
    assert found and ctgs == ["chrSim"], f"CheckEnvs contig check failed: {ctgs}, {found}"
    checks.append({"check": "checkenvs_compat", "status": "pass"})

    return checks


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run kd-clair3 C-helper parity, realigner SIMD, and CLI verification.")
    parser.add_argument("--stock-src", type=Path, required=True, help="Path to unmodified upstream Clair3 v2.0.6 src/ dir.")
    parser.add_argument("--kd-lib-dir", type=Path, default=REPO_ROOT, help="Directory containing built kd-clair3 libclair3*.so.")
    parser.add_argument("--kd-cli", type=Path, default=REPO_ROOT / "bin" / "kd-clair3", help="Path to kd-clair3 CLI executable.")
    parser.add_argument("--realigner", type=Path, default=REPO_ROOT / "preprocess" / "realign" / "realigner")
    parser.add_argument("--debruijn-graph", type=Path, default=REPO_ROOT / "preprocess" / "realign" / "debruijn_graph")
    parser.add_argument("--canidae-dir", type=Path, default=None, help="Optional research/canidae-fixtures/data dir.")
    parser.add_argument("--human-dir", type=Path, default=None, help="Optional research/real-data-qual/data/human dir.")
    parser.add_argument("--json-out", type=Path, default=None)
    args = parser.parse_args(argv)

    samtools = _find_samtools()
    report: dict = {"pileup_parity": [], "full_alignment_parity": [], "realigner_simd": None, "cli_checks": [], "total_diffs": 0}

    with tempfile.TemporaryDirectory(prefix="kd_clair3_parity_") as td:
        tmp = Path(td)
        stock_dir = tmp / "stock_build"
        # Compile unmodified stock upstream src/ as stock_libclair3 for exact differential parity
        subprocess.run(
            [
                sys.executable,
                str(REPO_ROOT / "build.py"),
                "--source-dir",
                str(args.stock_src),
                "--module-name",
                "stock_libclair3",
                "--output-dir",
                str(stock_dir),
                "--jobs",
                "4",
                "--quiet",
            ],
            check=True,
        )

        sys.path.insert(0, str(args.kd_lib_dir.resolve()))
        sys.path.insert(0, str(stock_dir.resolve()))
        stock_mod = importlib.import_module("stock_libclair3")
        kd_mod = importlib.import_module("libclair3")

        synth_bam, synth_ref, synth_cands = _build_synthetic_bam(tmp, samtools)

        # Synthetic pileup parity across modes (gvcf, call_snp_only, call_ht)
        for label, gvcf, snp_only, call_ht in (
            ("synthetic_default", False, False, False),
            ("synthetic_gvcf", True, False, False),
            ("synthetic_snp_only", False, True, False),
            ("synthetic_call_ht", True, False, True),
        ):
            r = compare_pileup(label, stock_mod, kd_mod, synth_bam, synth_ref, "chrSim:1-6000", gvcf=gvcf, call_snp_only=snp_only, call_ht=call_ht)
            report["pileup_parity"].append(r)

        # Synthetic full-alignment parity (standard, dwell-time, phased variant-matrix, empty candidates)
        ref_lines = [ln.strip() for ln in synth_ref.read_text(encoding="utf-8").splitlines() if not ln.startswith(">")]
        ref_full = "".join(ref_lines)
        snp_ref = ref_full[500]
        snp_alt = {"A": "C", "C": "G", "G": "T", "T": "A"}.get(snp_ref, "A")
        synth_phased = [(500, snp_ref, snp_alt, 1, 500)]
        for label, cands, dwell, vmat, phased in (
            ("synthetic_fa_standard", synth_cands, False, False, None),
            ("synthetic_fa_dwell", synth_cands, True, False, None),
            ("synthetic_fa_phased_variant_matrix", synth_cands, True, True, synth_phased),
            ("synthetic_fa_empty", [], False, False, None),
        ):
            r = compare_full_alignment(
                label, stock_mod, kd_mod, synth_bam, synth_ref, "chrSim:1-6000", cands, dwell=dwell, var_matrix=vmat, phased_snps=phased
            )
            report["full_alignment_parity"].append(r)

        # Optional Canidae real fixture parity
        if args.canidae_dir and (args.canidae_dir / "aligned_4c.bam").is_file():
            cbam = args.canidae_dir / "aligned_4c.bam"
            cref = args.canidae_dir / "genome_4c.fa"
            for reg in ("chr1:1-1000000", "chr2:1-1000000"):
                r = compare_pileup(f"canidae_{reg}", stock_mod, kd_mod, cbam, cref, reg, gvcf=True, call_snp_only=False, call_ht=False)
                report["pileup_parity"].append(r)
            # Extract first 40 pileup candidate positions on chr1 for full-alignment parity
            _, _, _, alt_info, _, _ = _run_pileup(kd_mod, cbam, cref, "chr1:1-1000000", gvcf=False, call_snp_only=False, call_ht=False)
            cands_4c = [int(item.decode().split("-")[0]) - 1 for item in alt_info[:40]]
            if cands_4c:
                r_fa = compare_full_alignment("canidae_chr1_fa", stock_mod, kd_mod, cbam, cref, "chr1:1-1000000", cands_4c, dwell=False, var_matrix=False)
                report["full_alignment_parity"].append(r_fa)

        # Optional HG002 real human fixture parity
        if args.human_dir and (args.human_dir / "hg002_chr21_30m_46m.bam").is_file():
            hbam = args.human_dir / "hg002_chr21_30m_46m.bam"
            href = args.human_dir / "grch38_chr21.fa"
            reg = "chr21:30000000-30500000"
            r = compare_pileup("hg002_chr21_30m_30.5m", stock_mod, kd_mod, hbam, href, reg, gvcf=True, call_snp_only=False, call_ht=False)
            report["pileup_parity"].append(r)
            _, _, _, alt_info, _, _ = _run_pileup(kd_mod, hbam, href, reg, gvcf=False, call_snp_only=False, call_ht=False)
            cands_h = [int(item.decode().split("-")[0]) - 1 for item in alt_info[:50]]
            if cands_h:
                r_fa = compare_full_alignment("hg002_chr21_fa", stock_mod, kd_mod, hbam, href, reg, cands_h, dwell=False, var_matrix=True)
                report["full_alignment_parity"].append(r_fa)

        # ARM64 NEON / x86_64 SSE2 realigner parity
        report["realigner_simd"] = verify_realigner_simd(
            args.realigner,
            args.debruijn_graph if args.debruijn_graph.is_file() else None,
        )

        # CLI, module import, --doctor, --memory-budget, gVCF unittest, CheckEnvs
        report["cli_checks"] = verify_cli_and_modules(args.kd_cli, synth_bam, synth_ref, tmp)

    total_checks = (
        len(report["pileup_parity"])
        + len(report["full_alignment_parity"])
        + 1
        + len(report["cli_checks"])
    )
    report["total_checks"] = total_checks
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(
        f"PASS: {total_checks}/{total_checks} checks passed "
        f"({len(report['pileup_parity'])} pileup parity, "
        f"{len(report['full_alignment_parity'])} full-alignment parity, "
        f"1 realigner SIMD parity, {len(report['cli_checks'])} CLI/module checks; 0 scientific diffs)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
