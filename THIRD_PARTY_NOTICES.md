# Third-Party Notices for kd-spades (AkitaAsm)

`kd-spades` (`0.1.0rc1`, suite `Kairyu-DNA`, internal codename `AkitaAsm`) is a Kairyu-DNA Apple Silicon ARM64, Linux ARM64, and RAM-budget packaging of upstream `ablab/spades` (`v4.3.0`, commit `a7f6e55b69f6b8eb87dfd7b014e22fc324a8a01b`).

## Upstream and Bundled Components

1. **SPAdes (`v4.3.0`)**
   - Upstream repository: `https://github.com/ablab/spades`
   - Pinned release tag / commit: `v4.3.0` (`a7f6e55b69f6b8eb87dfd7b014e22fc324a8a01b`)
   - License: GNU General Public License v2.0 (GPL-2.0, see `LICENSE` and `GPLv2.txt`)
   - Copyright: `Copyright (c) 2023-2024 SPAdes team; Copyright (c) 2015-2022 Saint Petersburg State University; Copyright (c) 2011-2014 Saint Petersburg Academic University`

2. **Vendored Dependencies in `ext/`**
   - `ext/src/bwa`: GPL-3.0 / MIT (upstream BWA in SPAdes `spades-bwa`, run as a separate executable)
   - `ext/src/easel`, `ext/src/hmmer`: BSD-3-Clause (HMMER / Easel)
   - `ext/src/edlib`: MIT License (Martin Sosic)
   - `ext/src/mimalloc`: MIT License (Microsoft)
   - `ext/src/zlib-ng`: Zlib License
   - `ext/src/samtools`: MIT / BSD-3-Clause
   - `ext/src/spoa`: MIT License
   - `ext/src/ssw`: MIT License
   - `ext/src/cppformat`: BSD-2-Clause
   - `ext/src/lexy`: BSL-1.0
   - `ext/src/nlopt`: LGPL / MIT
   - `ext/src/bamtools`: MIT License
   - `ext/src/gqf`: BSD-3-Clause
   - `ext/src/llvm`: Apache-2.0 with LLVM Exception / NCSA
   - `ext/include/boost`: BSL-1.0 (Boost Software License)
   - `ext/include/blaze`: BSD-3-Clause
   - `ext/src/python_libs/pyyaml3`: MIT License

3. **Dynamic Runtime Libraries**
   - `libbz2` (BSD-style), `ncurses` (MIT-style), `libpthread`, `libSystem` / `libc++`
   - OpenMP runtime: `libomp` on macOS Apple Clang (Apache-2.0 with LLVM Exception) or `libgomp` on Linux GCC (GPL-3.0 with GCC Runtime Library Exception).
