#!/usr/bin/env python3
"""Portable CFFI build script for libclair3 (Apple Silicon ARM64, Linux ARM64, Linux x86_64)."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys
import sysconfig
import tempfile
import warnings

from cffi import FFI

SAMVER = "1.24"
FILE_DIR = Path(__file__).resolve().parent
SRC_DIR = FILE_DIR / "src"
BUNDLED_HTSLIB_DIR = FILE_DIR / f"samtools-{SAMVER}" / f"htslib-{SAMVER}"
SOURCES = (
    "levenshtein.c",
    "medaka_bamiter.c",
    "medaka_common.c",
    "medaka_khcounter.c",
    "clair3_pileup.c",
    "clair3_full_alignment_dwell.c",
)


def _run_pkg_config(args: list[str]) -> list[str]:
    pkg_config = shutil.which("pkg-config")
    if not pkg_config:
        return []
    proc = subprocess.run(
        [pkg_config, *args],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        return []
    return shlex.split(proc.stdout.strip())


def _select_compiler() -> list[str]:
    env_cc = os.environ.get("CC", "").strip()
    if env_cc:
        parts = shlex.split(env_cc)
        if parts and shutil.which(parts[0]):
            return parts
    sys_cc = (sysconfig.get_config_var("CC") or "").strip()
    if sys_cc:
        parts = shlex.split(sys_cc)
        if parts and shutil.which(parts[0]):
            return parts
    for candidate in ("clang", "gcc", "cc") if sys.platform == "darwin" else ("gcc", "clang", "cc"):
        found = shutil.which(candidate)
        if found:
            return [found]
    raise RuntimeError("No C compiler found (checked CC, sysconfig, clang, gcc, cc)")


def _discover_htslib() -> tuple[list[str], list[str], list[str], list[str], list[str]]:
    """Return (include_dirs, lib_dirs, libraries, extra_objects, extra_link_args)."""
    include_dirs: list[str] = [str(SRC_DIR)]
    lib_dirs: list[str] = []
    libraries: list[str] = []
    extra_objects: list[str] = []
    extra_link_args: list[str] = []

    use_bundled = os.environ.get("KD_CLAIR3_USE_BUNDLED_HTSLIB", "").strip() == "1"
    bundled_static = BUNDLED_HTSLIB_DIR / "libhts.a"
    root_static = FILE_DIR / "libhts.a"
    static_candidate = bundled_static if bundled_static.is_file() else (root_static if root_static.is_file() else None)

    if (use_bundled or static_candidate is not None) and static_candidate is not None and BUNDLED_HTSLIB_DIR.is_dir():
        include_dirs.append(str(BUNDLED_HTSLIB_DIR))
        lib_dirs.append(str(BUNDLED_HTSLIB_DIR))
        extra_objects.append(str(static_candidate))
        # Query static dependency libraries when pkg-config knows them; fall back to minimal portable set.
        static_flags = _run_pkg_config(["--static", "--libs", "htslib"])
        if static_flags:
            for tok in static_flags:
                if tok.startswith("-L"):
                    lib_dirs.append(tok[2:])
                elif tok.startswith("-l") and tok != "-lhts":
                    libraries.append(tok[2:])
                elif tok == "-pthread":
                    extra_link_args.append(tok)
        else:
            libraries.extend(["z", "bz2", "lzma", "m", "pthread"])
            if _run_pkg_config(["--libs", "libdeflate"]):
                libraries.append("deflate")
        return _dedup(include_dirs), _dedup(lib_dirs), _dedup(libraries), extra_objects, _dedup(extra_link_args)

    # Prefer pkg-config htslib (works on Homebrew macOS ARM64, Ubuntu libhts-dev, and Conda).
    cflags = _run_pkg_config(["--cflags", "htslib"])
    libs = _run_pkg_config(["--libs", "htslib"])
    if libs:
        for tok in cflags:
            if tok.startswith("-I"):
                include_dirs.append(tok[2:])
        for tok in libs:
            if tok.startswith("-L"):
                lib_dirs.append(tok[2:])
            elif tok.startswith("-l"):
                libraries.append(tok[2:])
            elif tok.startswith("-Wl,"):
                extra_link_args.append(tok)
    else:
        # Fallback prefix discovery (PREFIX, CONDA_PREFIX, Homebrew, /usr/local, /usr).
        prefixes = [
            os.environ.get("PREFIX", ""),
            os.environ.get("CONDA_PREFIX", ""),
            "/opt/homebrew/opt/htslib",
            "/opt/homebrew",
            "/usr/local/opt/htslib",
            "/usr/local",
            "/usr",
        ]
        for pref in prefixes:
            if not pref:
                continue
            inc = Path(pref) / "include"
            lib = Path(pref) / "lib"
            if (inc / "htslib" / "sam.h").is_file():
                include_dirs.append(str(inc))
                if lib.is_dir():
                    lib_dirs.append(str(lib))
                break
        libraries.append("hts")

    libraries.append("m")

    # Embed rpath for non-system library directories (Homebrew, Conda) so libclair3 loads cleanly from dist/.
    system_dirs = {"/usr/lib", "/usr/lib64", "/lib", "/lib64", "/usr/lib/aarch64-linux-gnu", "/usr/lib/x86_64-linux-gnu"}
    for ldir in _dedup(lib_dirs):
        if ldir and ldir not in system_dirs:
            extra_link_args.append(f"-Wl,-rpath,{ldir}")

    return _dedup(include_dirs), _dedup(lib_dirs), _dedup(libraries), extra_objects, _dedup(extra_link_args)


def _dedup(items: list[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        if item and item not in seen:
            seen.add(item)
            out.append(item)
    return out


def _sanitize_flags(flags: list[str]) -> list[str]:
    forbidden = ("-march=native", "-mcpu=native", "-mtune=native")
    for flag in flags:
        for bad in forbidden:
            if bad in flag:
                raise RuntimeError(f"Non-portable CPU flag rejected: {flag}")
    return flags


def _make_ffibuilder(src_dir: Path, module_name: str = "libclair3") -> FFI:
    ffibuilder = FFI()
    ffibuilder.set_source(
        module_name,
        r"""
        #include "kvec.h"
        #include "khash.h"
        #include "levenshtein.h"
        #include "medaka_bamiter.h"
        #include "medaka_common.h"
        #include "medaka_khcounter.h"
        #include "clair3_pileup.h"
        #include "clair3_full_alignment_dwell.h"
        """,
    )
    cdef = [
        "typedef struct { ...; } bam_fset;\n"
        "bam_fset* create_bam_fset(char* fname, char* fasta_path);\n"
        "void destroy_bam_fset(bam_fset* fset);"
    ]
    for header in ("clair3_pileup.h", "clair3_full_alignment_dwell.h"):
        lines = "".join(
            line
            for line in (src_dir / header).read_text(encoding="utf-8").splitlines(keepends=True)
            if not line.startswith("#")
        )
        cdef.append(lines)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="String literal found in cdef")
        ffibuilder.cdef("\n\n".join(cdef))
    return ffibuilder


def build_libclair3(
    output_dir: Path,
    jobs: int = 4,
    verbose: bool = True,
    src_dir: Path | None = None,
    module_name: str = "libclair3",
) -> list[Path]:
    src_dir = (src_dir or SRC_DIR).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    cc = _select_compiler()
    include_dirs, lib_dirs, libraries, extra_objects, extra_link_args = _discover_htslib()
    include_dirs = _dedup([str(src_dir), *[d for d in include_dirs if Path(d).resolve() != SRC_DIR.resolve()]])

    py_inc = sysconfig.get_path("include")
    py_platinc = sysconfig.get_path("platinclude")
    if py_inc:
        include_dirs.append(py_inc)
    if py_platinc and py_platinc != py_inc:
        include_dirs.append(py_platinc)
    include_dirs = _dedup(include_dirs)

    compile_flags = ["-std=c99", "-O3", "-fPIC", "-pthread"]
    machine = platform.machine().lower()
    if machine in {"aarch64", "arm64"}:
        compile_flags.append("-march=armv8-a+simd")
    _sanitize_flags(compile_flags)

    ext_suffix = sysconfig.get_config_var("EXT_SUFFIX") or ".so"
    target_tagged = output_dir / f"{module_name}{ext_suffix}"
    target_plain = output_dir / f"{module_name}.so"

    ffibuilder = _make_ffibuilder(src_dir, module_name=module_name)
    with tempfile.TemporaryDirectory(prefix="kd_clair3_build_") as tmpdir:
        tmp = Path(tmpdir)
        c_wrapper = tmp / f"{module_name}.c"
        ffibuilder.emit_c_code(str(c_wrapper))

        all_sources = [c_wrapper] + [src_dir / s for s in SOURCES]
        inc_args = [f"-I{d}" for d in include_dirs]

        def _compile_one(src: Path) -> Path:
            obj = tmp / f"{src.stem}.o"
            cmd = [*cc, *compile_flags, *inc_args, "-c", str(src), "-o", str(obj)]
            if verbose:
                print(" ".join(shlex.quote(c) for c in cmd), flush=True)
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
            if proc.stdout and verbose:
                print(proc.stdout, end="", flush=True)
            if proc.returncode != 0:
                raise RuntimeError(f"Compilation failed for {src} (rc={proc.returncode}):\n{proc.stdout}")
            return obj

        workers = max(1, min(jobs, len(all_sources)))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            objects = list(pool.map(_compile_one, all_sources))

        if sys.platform == "darwin":
            link_mode = ["-bundle", "-undefined", "dynamic_lookup"]
        else:
            link_mode = ["-shared", "-pthread"]

        link_cmd = [
            *cc,
            *link_mode,
            *[str(o) for o in objects],
            *extra_objects,
            *[f"-L{d}" for d in lib_dirs],
            *[f"-l{lib}" for lib in libraries],
            *extra_link_args,
            "-o",
            str(target_tagged),
        ]
        _sanitize_flags(link_cmd)
        if verbose:
            print(" ".join(shlex.quote(c) for c in link_cmd), flush=True)
        proc = subprocess.run(link_cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
        if proc.stdout and verbose:
            print(proc.stdout, end="", flush=True)
        if proc.returncode != 0:
            raise RuntimeError(f"Linking {module_name} failed (rc={proc.returncode}):\n{proc.stdout}")

    produced = [target_tagged]
    if target_tagged.resolve() != target_plain.resolve():
        shutil.copy2(target_tagged, target_plain)
        produced.append(target_plain)
    return produced


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build portable libclair3 CFFI extension.")
    parser.add_argument("--output-dir", type=Path, default=FILE_DIR)
    parser.add_argument("--source-dir", type=Path, default=SRC_DIR)
    parser.add_argument("--module-name", default="libclair3")
    parser.add_argument(
        "-j",
        "--jobs",
        type=int,
        default=int(os.environ.get("KD_CLAIR3_JOBS", "4")),
        help="Parallel compiler jobs (default: 4).",
    )
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args(argv)
    produced = build_libclair3(
        args.output_dir,
        jobs=args.jobs,
        verbose=not args.quiet,
        src_dir=args.source_dir,
        module_name=args.module_name,
    )
    if not args.quiet:
        print("Built:", ", ".join(str(p) for p in produced), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
