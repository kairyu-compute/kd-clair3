"""kd-clair3 (BorderCall) CLI wrapper around Clair3 run_clair3.sh / run_clair3.py."""

from __future__ import annotations

import os
from pathlib import Path
import shlex
import subprocess
import sys

from kd_clair3 import CODENAME, UPSTREAM_COMMIT, UPSTREAM_REPO, UPSTREAM_TAG, __version__
from kd_clair3.budget import InvalidMemoryBudgetError, compute_budget_plan
from kd_clair3.doctor import find_tool, run_doctor


def _version_string() -> str:
    return f"kd-clair3 {__version__} ({CODENAME}; upstream {UPSTREAM_REPO} {UPSTREAM_TAG} @ {UPSTREAM_COMMIT})"


def _help_text() -> str:
    return f"""{_version_string()}

Usage:
  kd-clair3 --version
  kd-clair3 --help
  kd-clair3 --doctor [--json]
  kd-clair3 [--memory-budget <SIZE>] [--dry-run] [Clair3 run_clair3.sh options...]

BorderCall (kd-clair3) options:
  -V, --version                 Print kd-clair3 version and pinned upstream Clair3 revision.
  -h, --help                    Show this help message (use --clair3-help for full upstream flags).
  --clair3-help                 Forward --help directly to upstream run_clair3.py.
  --doctor                      Check ARM64/CPU/PyTorch/MPS runtime, compiled libclair3/C helpers,
                                and Kairyu-DNA sibling tools (kd-samtools, kd-whatshap, kd-minimap2,
                                kd-bcftools). Add --json for machine-readable output.
  --memory-budget <SIZE>        Advisory memory budget (e.g. 2G, 4G, 8G, 16G). Caps --threads,
                                --chunk_size, and parallel workers when not explicitly overridden
                                by the user, and logs the active plan to stderr.
  --dry-run                     Validate kd-clair3 options and print the resolved Clair3 command
                                without executing the calling pipeline.

External pre-trained models:
  Pre-trained PyTorch models are kept unbundled to keep the repository lightweight.
  Pass --model_path <DIR> (or set KD_CLAIR3_MODEL_DIR) pointing to a downloaded Clair3
  PyTorch model directory containing pileup.pt and full_alignment.pt.

Common upstream Clair3 options (forwarded verbatim to run_clair3.sh):
  -b, --bam_fn <BAM>            Input coordinate-sorted, indexed BAM/CRAM file.
  -f, --ref_fn <FASTA>          Input indexed reference FASTA file.
  -m, --model_path <DIR>        Path to unbundled pre-trained PyTorch model directory.
  -t, --threads <INT>           Number of threads (auto-derived if --memory-budget is set).
  -p, --platform <ont|hifi|ilmn> Sequencing platform.
  -o, --output <DIR>            Output directory.
  --chunk_size <INT>            Genomic chunk size in bp (default 5000000; scaled by --memory-budget).
"""


def _extract_option_value(args: list[str], names: tuple[str, ...]) -> tuple[str | None, bool]:
    """Return (value, present) for the last occurrence of any flag in names."""
    found_val: str | None = None
    present = False
    i = 0
    while i < len(args):
        tok = args[i]
        matched = False
        for name in names:
            if tok == name:
                present = True
                if i + 1 < len(args):
                    found_val = args[i + 1]
                    i += 2
                else:
                    found_val = None
                    i += 1
                matched = True
                break
            if tok.startswith(name + "="):
                present = True
                found_val = tok.split("=", 1)[1]
                i += 1
                matched = True
                break
            # Support short glued form like -t4
            if len(name) == 2 and name.startswith("-") and tok.startswith(name) and len(tok) > 2:
                present = True
                found_val = tok[2:]
                i += 1
                matched = True
                break
        if not matched:
            i += 1
    return found_val, present


def _parse_int_or_none(val: str | None, flag_name: str) -> int | None:
    if val is None:
        return None
    try:
        return int(val)
    except ValueError as exc:
        raise InvalidMemoryBudgetError(f"Invalid integer for {flag_name}: '{val}'") from exc


def resolve_paths(repo_root: Path | None = None, dist_dir: Path | None = None) -> tuple[Path, Path | None]:
    if repo_root is None:
        repo_root = Path(__file__).resolve().parent.parent
    if dist_dir is None:
        env_dist = os.environ.get("KD_CLAIR3_DIST_DIR", "").strip()
        if env_dist:
            dist_dir = Path(env_dist)
        else:
            candidate = repo_root.parent / "dist"
            dist_dir = candidate if candidate.is_dir() else None
    return repo_root, dist_dir


def main(
    argv: list[str] | None = None,
    *,
    repo_root: Path | None = None,
    dist_dir: Path | None = None,
) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    repo_root, dist_dir = resolve_paths(repo_root, dist_dir)

    if not args:
        print(_help_text())
        return 0

    # Extract kd-clair3 wrapper-specific flags while preserving all Clair3 pass-through args.
    passthrough: list[str] = []
    memory_budget_spec: str | None = None
    want_doctor = False
    doctor_json = False
    dry_run = False
    want_version = False
    want_help = False
    want_clair3_help = False

    i = 0
    while i < len(args):
        tok = args[i]
        if tok == "--":
            passthrough.extend(args[i + 1 :])
            break
        if tok in ("-V", "--version") and len(args) == 1:
            want_version = True
            i += 1
        elif tok in ("-h", "--help") and len(args) == 1:
            want_help = True
            i += 1
        elif tok == "--clair3-help":
            want_clair3_help = True
            i += 1
        elif tok == "--doctor":
            want_doctor = True
            i += 1
        elif tok == "--json":
            doctor_json = True
            i += 1
        elif tok == "--dry-run":
            dry_run = True
            i += 1
        elif tok == "--memory-budget":
            if i + 1 >= len(args):
                print("[kd-clair3][ERROR] --memory-budget requires a size argument (e.g. 4G).", file=sys.stderr)
                return 2
            memory_budget_spec = args[i + 1]
            i += 2
        elif tok.startswith("--memory-budget="):
            memory_budget_spec = tok.split("=", 1)[1]
            i += 1
        else:
            passthrough.append(tok)
            i += 1

    if want_version:
        print(_version_string())
        return 0
    if want_help:
        print(_help_text())
        return 0
    if want_doctor:
        return run_doctor(repo_root, dist_dir=dist_dir, as_json=doctor_json)

    # Build runtime environment ensuring compiled libclair3 and Clair3 modules are discoverable.
    env = os.environ.copy()
    py_paths: list[str] = []
    if dist_dir is not None and dist_dir.is_dir():
        py_paths.append(str(dist_dir))
        env.setdefault("KD_CLAIR3_REALIGN_DIR", str(dist_dir))
    py_paths.append(str(repo_root))
    existing_pp = env.get("PYTHONPATH", "")
    if existing_pp:
        py_paths.append(existing_pp)
    env["PYTHONPATH"] = os.pathsep.join(py_paths)
    env.setdefault("KD_CLAIR3_PYTHON", sys.executable)

    if want_clair3_help:
        run_sh = repo_root / "run_clair3.sh"
        proc = subprocess.run([str(run_sh), "--help"], env=env, check=False)
        return int(proc.returncode)

    # Parse and apply advisory --memory-budget while strictly respecting explicit user overrides.
    if memory_budget_spec is not None:
        threads_val, has_threads = _extract_option_value(passthrough, ("-t", "--threads"))
        chunk_val, has_chunk = _extract_option_value(passthrough, ("--chunk_size",))
        try:
            user_threads = _parse_int_or_none(threads_val, "--threads") if has_threads else None
            user_chunk = _parse_int_or_none(chunk_val, "--chunk_size") if has_chunk else None
            plan = compute_budget_plan(
                memory_budget_spec,
                user_threads=user_threads,
                user_chunk_size=user_chunk,
            )
        except InvalidMemoryBudgetError as exc:
            print(f"[kd-clair3][ERROR] {exc}", file=sys.stderr)
            return 2

        print(plan.format_stderr_line(), file=sys.stderr, flush=True)
        if not has_threads:
            passthrough.extend(["--threads", str(plan.effective_threads)])
        if not has_chunk:
            passthrough.extend(["--chunk_size", str(plan.effective_chunk_size)])
        env["KD_CLAIR3_MEMORY_BUDGET_BYTES"] = str(plan.budget_bytes)
        env["KD_CLAIR3_PARALLEL_WORKERS"] = str(plan.effective_parallel_workers)
        env["OMP_NUM_THREADS"] = str(plan.omp_threads)
        env["OPENBLAS_NUM_THREADS"] = str(plan.omp_threads)

    # Fill model path from KD_CLAIR3_MODEL_DIR if user omitted --model_path.
    _, has_model = _extract_option_value(passthrough, ("-m", "--model_path"))
    if not has_model and env.get("KD_CLAIR3_MODEL_DIR"):
        passthrough.extend(["--model_path", env["KD_CLAIR3_MODEL_DIR"]])

    # Auto-resolve Kairyu sibling tools when user did not pass explicit overrides.
    _, has_samtools = _extract_option_value(passthrough, ("--samtools",))
    if not has_samtools:
        st = find_tool(["kd-samtools", "colliebam", "samtools"], repo_root)
        if st["found"] and st["path"]:
            passthrough.extend(["--samtools", st["path"]])

    _, has_whatshap = _extract_option_value(passthrough, ("--whatshap",))
    if not has_whatshap:
        wh = find_tool(["kd-whatshap", "shibahap", "whatshap"], repo_root)
        if wh["found"] and wh["path"]:
            passthrough.extend(["--whatshap", wh["path"]])

    run_sh = repo_root / "run_clair3.sh"
    cmd = [str(run_sh), *passthrough]
    if dry_run:
        print("DRY_RUN:", " ".join(shlex.quote(c) for c in cmd))
        return 0

    proc = subprocess.run(cmd, env=env, check=False)
    return int(proc.returncode)


if __name__ == "__main__":
    raise SystemExit(main())
