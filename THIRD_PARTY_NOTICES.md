# Third-Party Notices for kd-clair3 (BorderCall)

`kd-clair3` (`0.1.0rc1`, codename `BorderCall`) is Kairyu-DNA's portable ARM64 and x86_64 derivative of upstream `HKU-BAL/Clair3` `v2.0.6` (commit `aa4bb3773a54fe1e2ddad5b210dfe92f14945635`, BSD-3-Clause). Upstream `LICENSE.md` is preserved verbatim.

## Upstream base codebase

- **Clair3 (`HKU-BAL/Clair3`, tag `v2.0.6`, commit `aa4bb3773a54fe1e2ddad5b210dfe92f14945635`)**
  - Copyright: Copyright 2021 The University of Hong Kong, Department of Computer Science
  - License: BSD-3-Clause (`LICENSE.md`)

## Bundled source components in this repository

- **`src/khash.h` and `src/kvec.h` (klib)**
  - Copyright: Copyright (c) 2008, 2009, 2011 Attractive Chaos
  - License: MIT License

- **`src/levenshtein.c` and `src/levenshtein.h`**
  - Copyright: Copyright (c) 2015 Titus Wormer
  - License: MIT License

- **`src/csv.c` and `src/csv.h`**
  - Copyright: Copyright (c) 2019 Jan Doczy
  - License: MIT License

- **`src/sam.h` (HTSlib reference header bundled upstream)**
  - Copyright: Copyright (C) 2008-2023 Genome Research Ltd.; Copyright (C) 2010, 2012, 2013 Broad Institute (Author: Heng Li)
  - License: MIT / Expat License

- **`src/medaka_bamiter.{c,h}`, `src/medaka_common.{c,h}`, `src/medaka_khcounter.{c,h}`, and `preprocess/medaka_utils.py`**
  - Provenance: Bundled in upstream `HKU-BAL/Clair3` and originally adapted from `nanoporetech/medaka` (Oxford Nanopore Technologies).
  - License notice: Historically licensed under MPL-2.0 when forked into Clair3 v0.1-r11; current upstream `nanoporetech/medaka` uses the Oxford Nanopore Technologies PLC. Public License Version 2.0 (an MPL-2.0 derivative). Upstream `HKU-BAL/Clair3` distributes the repository under BSD-3-Clause while retaining medaka attribution notes.

- **`preprocess/realign/ssw.c`, `ssw.h`, `ssw_cpp.cpp`, and `ssw_cpp.h` (SSW Library)**
  - Copyright: Copyright (c) 2012-2015 Boston College (Mengyao Zhao, Wan-Ping Lee)
  - License: MIT License
  - Note: `kd-clair3` adds `preprocess/realign/ssw_neon.h` (BSD-3-Clause) to translate the 18 SSE2 intrinsics used by `ssw.c` onto portable ARM64 NEON.

- **`preprocess/realign/realigner.{cpp,h}` and `preprocess/realign/debruijn_graph.{cpp,h}`**
  - Copyright: Copyright 2020 Google LLC; Copyright 2021 The University of Hong Kong, Department of Computer Science (adapted from DeepVariant)
  - License: BSD-3-Clause

- **`shared/intervaltree/` (`intervaltree` and bundled `sortedcontainers`)**
  - Copyright: Copyright 2013-2018 Chaim Leib Halbert, Modifications Copyright 2014 Konstantin Tretyakov (`intervaltree`); Grant Jenks (`sortedcontainers`)
  - License: Apache License 2.0

## Dynamically linked and build-time third-party libraries

- **HTSlib (`libhts`, v1.24 via Homebrew on macOS ARM64 or distro `libhts-dev` on Ubuntu 24.04)**
  - License: MIT / Expat and BSD-3-Clause
  - Role: BAM/CRAM/FASTA indexed I/O linked dynamically into `libclair3` (with optional static `libhts.a` target in `Makefile`).

- **Boost Graph Library headers (optional build-time only)**
  - License: Boost Software License 1.0 (BSL-1.0)
  - Role: Optional header-only build dependency for `preprocess/realign/debruijn_graph` (Illumina short-read realignment only).

## Unbundled external runtime tools and pre-trained models

The following components are not bundled in this repository and are invoked as separate external processes or loaded at runtime by user configuration:

- **PyTorch / NumPy / CFFI**: BSD-3-Clause (PyTorch, NumPy) and MIT (CFFI).
- **Pre-trained Clair3 PyTorch models**: Kept strictly unbundled (not committed to git). Users download models on demand from HKU or Oxford Nanopore Rerio and pass `--model_path <DIR>` or set `KD_CLAIR3_MODEL_DIR`.
- **`samtools` / `kd-samtools` (`CollieBAM`)**: MIT / BSD-3-Clause.
- **`whatshap` / `kd-whatshap` (`ShibaHap`)**: MIT License.
- **`minimap2` / `kd-minimap2` (`WhippetMap`)**: MIT License.
- **`bcftools` / `kd-bcftools` (`AkitaVCF`)**: MIT / Expat (`AkitaVCF` builds without GSL).
- **`longphase` (optional external phaser, not bundled)**: GPL-3.0 (`twolinin/longphase`). Only invoked as a separate subprocess if the user explicitly requests `--longphase_for_phasing` or `--use_longphase_*`, and excluded from the default `make helpers` build and `dist/` artifacts.
- **GNU `parallel` (optional external job runner, subprocess only)**: GPL-3.0.
