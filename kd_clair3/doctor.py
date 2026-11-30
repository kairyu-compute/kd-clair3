"""Runtime environment diagnostics (--doctor) for kd-clair3."""

from __future__ import annotations

import ctypes
import importlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from typing import Any

from kd_clair3 import CODENAME, UPSTREAM_COMMIT, UPSTREAM_REPO, UPSTREAM_TAG, __version__


def _candidate_sibling_dirs(repo_root: Path) -> list[Path]:
    """Return candidate directories where Kairyu-DNA sibling dist binaries may live."""
    dirs: list[Path] = []
    # Standard Kairyu workspace layout: projects/kd-clair3/repo -> projects/*/dist
    projects_dir = repo_root.parent.parent
    if projects_dir.is_dir():
        for project_name in ("colliebam", "shibahap", "whippetmap", "akitavcf"):
            dist_dir = projects_dir / project_name / "dist"
            if dist_dir.is_dir():
                dirs.append(dist_dir)
    # Also check sibling dist dir next to repo_root
    own_dist = repo_root.parent / "dist"
    if own_dist.is_dir():
        dirs.append(own_dist)
    return dirs


def find_tool(names: list[str], repo_root: Path) -> dict[str, Any]:
    """Locate the first available executable among preferred tool names."""
    search_dirs = _candidate_sibling_dirs(repo_root)
    for name in names:
        # Check PATH first
        found = shutil.which(name)
        if found:
            return {
                "found": True,
                "name": name,
                "path": str(Path(found).resolve()),
                "source": "PATH",
                "version": _probe_version(found),
            }
        # Check sibling Kairyu dist directories
        for d in search_dirs:
            cand = d / name
            if cand.is_file() and os.access(cand, os.X_OK):
                return {
                    "found": True,
                    "name": name,
                    "path": str(cand.resolve()),
                    "source": f"sibling:{d.parent.name}/dist",
                    "version": _probe_version(str(cand)),
                }
    return {
        "found": False,
        "name": names[0],
        "checked": names,
        "path": None,
        "source": None,
        "version": None,
    }


def _probe_version(binary_path: str) -> str | None:
    for flag in ("--version", "-V"):
        try:
            proc = subprocess.run(
                [binary_path, flag],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=5,
                check=False,
            )
            text = (proc.stdout or "").strip()
            if text:
                return text.splitlines()[0][:120]
        except Exception:
            continue
    return None


def _detect_total_memory_bytes() -> int | None:
    try:
        if sys.platform == "darwin":
            out = subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True, timeout=3).strip()
            return int(out)
        if hasattr(os, "sysconf"):
            pages = os.sysconf("SC_PHYS_PAGES")
            page_size = os.sysconf("SC_PAGE_SIZE")
            if pages > 0 and page_size > 0:
                return int(pages * page_size)
    except Exception:
        pass
    return None


def _check_python_ml_runtime() -> dict[str, Any]:
    info: dict[str, Any] = {
        "executable": sys.executable,
        "version": platform.python_version(),
        "machine": platform.machine(),
        "arm64_native": platform.machine().lower() in {"arm64", "aarch64"},
        "numpy": None,
        "cffi": None,
        "torch": None,
        "torch_mps_built": False,
        "torch_mps_available": False,
        "torch_cuda_available": False,
        "torch_cpu_threads": None,
        "recommended_device": "cpu",
    }
    for mod_name in ("numpy", "cffi"):
        try:
            mod = importlib.import_module(mod_name)
            info[mod_name] = getattr(mod, "__version__", "installed")
        except Exception:
            info[mod_name] = None

    try:
        import torch  # type: ignore

        info["torch"] = getattr(torch, "__version__", "installed")
        info["torch_cpu_threads"] = int(torch.get_num_threads())
        mps_backend = getattr(getattr(torch, "backends", None), "mps", None)
        if mps_backend is not None:
            info["torch_mps_built"] = bool(mps_backend.is_built())
            info["torch_mps_available"] = bool(mps_backend.is_available())
        info["torch_cuda_available"] = bool(torch.cuda.is_available())
        if info["torch_cuda_available"]:
            info["recommended_device"] = "cuda"
        elif info["torch_mps_available"]:
            info["recommended_device"] = "mps (CPU default in Clair3; MPS runtime ready)"
        else:
            info["recommended_device"] = "cpu"
    except Exception:
        info["torch"] = None
    return info


def _check_libclair3(search_dirs: list[Path]) -> dict[str, Any]:
    for d in reversed(search_dirs):
        s = str(d)
        if d.is_dir():
            if s in sys.path:
                sys.path.remove(s)
            sys.path.insert(0, s)
    try:
        mod = importlib.import_module("libclair3")
        has_pileup = hasattr(mod.lib, "calculate_clair3_pileup")
        has_fa = hasattr(mod.lib, "calculate_clair3_full_alignment")
        has_fset = hasattr(mod.lib, "create_bam_fset")
        return {
            "loaded": bool(has_pileup and has_fa and has_fset),
            "path": str(Path(mod.__file__).resolve()) if getattr(mod, "__file__", None) else None,
            "featlenclair3": int(getattr(mod.lib, "featlenclair3", 0)),
            "symbols": {
                "calculate_clair3_pileup": has_pileup,
                "calculate_clair3_full_alignment": has_fa,
                "create_bam_fset": has_fset,
            },
            "error": None,
        }
    except Exception as exc:
        return {
            "loaded": False,
            "path": None,
            "featlenclair3": None,
            "symbols": {},
            "error": str(exc),
        }


def _check_shared_helper(filename: str, symbol: str, search_dirs: list[Path]) -> dict[str, Any]:
    for d in search_dirs:
        cand = d / filename
        if cand.is_file():
            try:
                lib = ctypes.CDLL(str(cand))
                has_sym = hasattr(lib, symbol)
                return {
                    "loaded": has_sym,
                    "path": str(cand.resolve()),
                    "symbol": symbol,
                    "error": None if has_sym else f"Missing symbol {symbol}",
                }
            except Exception as exc:
                return {
                    "loaded": False,
                    "path": str(cand.resolve()),
                    "symbol": symbol,
                    "error": str(exc),
                }
    return {
        "loaded": False,
        "path": None,
        "symbol": symbol,
        "error": "not built",
    }


def collect_doctor_report(repo_root: Path, dist_dir: Path | None = None) -> dict[str, Any]:
    lib_search: list[Path] = []
    if dist_dir is not None and dist_dir.is_dir():
        lib_search.append(dist_dir)
    if repo_root.is_dir():
        lib_search.append(repo_root)

    realign_search: list[Path] = []
    if dist_dir is not None and dist_dir.is_dir():
        realign_search.append(dist_dir)
    realign_dir = repo_root / "preprocess" / "realign"
    if realign_dir.is_dir():
        realign_search.append(realign_dir)

    runtime = _check_python_ml_runtime()
    libclair3_status = _check_libclair3(lib_search)
    realigner_status = _check_shared_helper("realigner", "realign_reads", realign_search)
    dbg_status = _check_shared_helper("debruijn_graph", "get_consensus", realign_search)

    siblings = {
        "samtools": find_tool(["kd-samtools", "colliebam", "samtools"], repo_root),
        "whatshap": find_tool(["kd-whatshap", "shibahap", "whatshap"], repo_root),
        "minimap2": find_tool(["kd-minimap2", "whippetmap", "minimap2"], repo_root),
        "bcftools": find_tool(["kd-bcftools", "akitavcf", "bcftools"], repo_root),
    }
    optional_tools = {
        "parallel": find_tool(["parallel"], repo_root),
        "pypy3": find_tool(["pypy3"], repo_root),
        "longphase": find_tool(["longphase"], repo_root),
    }

    total_mem = _detect_total_memory_bytes()
    model_dir_env = os.environ.get("KD_CLAIR3_MODEL_DIR", "")
    core_ok = bool(libclair3_status["loaded"] and siblings["samtools"]["found"])

    return {
        "tool": "kd-clair3",
        "version": __version__,
        "codename": CODENAME,
        "upstream": {
            "repo": UPSTREAM_REPO,
            "tag": UPSTREAM_TAG,
            "commit": UPSTREAM_COMMIT,
        },
        "host": {
            "os": platform.system(),
            "release": platform.release(),
            "arch": platform.machine(),
            "cpu_count": os.cpu_count() or 1,
            "total_memory_gib": round(total_mem / (1024 ** 3), 2) if total_mem else None,
        },
        "runtime": runtime,
        "native_helpers": {
            "libclair3": libclair3_status,
            "realigner": realigner_status,
            "debruijn_graph": dbg_status,
        },
        "sibling_tools": siblings,
        "optional_tools": optional_tools,
        "models": {
            "bundled": False,
            "model_dir_env": model_dir_env or None,
            "note": "Pre-trained PyTorch models are unbundled; pass --model_path <DIR> or set KD_CLAIR3_MODEL_DIR.",
        },
        "status": "ok" if core_ok else "degraded",
    }


def format_doctor_report(report: dict[str, Any]) -> str:
    host = report["host"]
    rt = report["runtime"]
    helpers = report["native_helpers"]
    lines = [
        f"kd-clair3 {report['version']} ({report['codename']})",
        f"Upstream: {report['upstream']['repo']} {report['upstream']['tag']} ({report['upstream']['commit']})",
        f"Host: {host['os']} {host['release']} ({host['arch']}, {host['cpu_count']} CPUs"
        + (f", {host['total_memory_gib']} GiB RAM)" if host["total_memory_gib"] else ")"),
        "",
        "Python & ML runtime:",
        f"  python: {rt['version']} ({rt['executable']}) [arm64_native={rt['arm64_native']}]",
        f"  numpy:  {rt['numpy'] or 'missing'}",
        f"  cffi:   {rt['cffi'] or 'missing'}",
        f"  torch:  {rt['torch'] or 'not installed (required for neural calling)'}",
        f"  accel:  mps_built={rt['torch_mps_built']} mps_available={rt['torch_mps_available']} "
        f"cuda_available={rt['torch_cuda_available']} recommended={rt['recommended_device']}",
        "",
        "Compiled C/C++ helpers:",
    ]
    l3 = helpers["libclair3"]
    lines.append(
        f"  libclair3:      {'OK' if l3['loaded'] else 'MISSING'} "
        f"({l3['path'] if l3['loaded'] else l3['error']})"
    )
    rl = helpers["realigner"]
    lines.append(
        f"  realigner:      {'OK' if rl['loaded'] else 'MISSING'} "
        f"({rl['path'] if rl['loaded'] else rl['error']})"
    )
    dbg = helpers["debruijn_graph"]
    lines.append(
        f"  debruijn_graph: {'OK' if dbg['loaded'] else 'OPTIONAL/NOT BUILT'} "
        f"({dbg['path'] if dbg['loaded'] else dbg['error']})"
    )

    lines.append("")
    lines.append("Kairyu-DNA sibling tools:")
    for key in ("samtools", "whatshap", "minimap2", "bcftools"):
        entry = report["sibling_tools"][key]
        if entry["found"]:
            ver = f" [{entry['version']}]" if entry["version"] else ""
            lines.append(f"  {key:10s} OK ({entry['name']} via {entry['source']}: {entry['path']}){ver}")
        else:
            lines.append(f"  {key:10s} MISSING (checked: {', '.join(entry['checked'])})")

    lines.append("")
    lines.append("Optional pipeline tools:")
    for key in ("parallel", "pypy3", "longphase"):
        entry = report["optional_tools"][key]
        if entry["found"]:
            lines.append(f"  {key:10s} OK ({entry['path']})")
        else:
            lines.append(f"  {key:10s} not found (optional)")

    lines.append("")
    lines.append(f"Models: unbundled ({report['models']['note']})")
    lines.append(f"Overall status: {report['status'].upper()}")
    return "\n".join(lines)


def run_doctor(repo_root: Path, dist_dir: Path | None = None, as_json: bool = False) -> int:
    report = collect_doctor_report(repo_root, dist_dir=dist_dir)
    if as_json:
        print(json.dumps(report, indent=2))
    else:
        print(format_doctor_report(report))
    return 0 if report["status"] == "ok" else 1
