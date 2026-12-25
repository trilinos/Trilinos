#!/usr/bin/env bash
# SPDX-License-Identifier: LGPL-2.1-or-later
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
RATTLE_DSP="${RATTLE_DSP:-/home/offlineartisan/rattle}"
cd "$ROOT"
mkdir -p build
bazel test --disk_cache="$CACHE" --nocache_test_results //trilinos_kernels:all
bazel build --disk_cache="$CACHE" //:trilinos_bridge //:libtrilinos_rattle.so
cp -f bazel-bin/libtrilinos_rattle.so build/libtrilinos_rattle.so
if grep -rnE '^\s*axiom\b|\bpostulate\b|\bsorry\b|\bunproved\b|proved\s*=\s*False' trilinos_kernels src proofs BUILD.bazel; then exit 1; fi
if grep -rnE '^\s*[^/]*\bunsafe\b' trilinos_kernels/src/; then exit 1; fi
if python3 "$RATTLE_DSP/docs/dsp/tools/dup_scan.py" --min 2 --extra "$ROOT" | grep -q "DUPLICATE"; then exit 1; fi
if [ "$(objdump -d \
    --disassemble=trilinos_rattle_fad_mul_soa8_base \
    --disassemble=trilinos_rattle_fad_mul_soa8_opt \
    --disassemble=trilinos_rattle_fad_exp_soa8_base \
    --disassemble=trilinos_rattle_fad_exp_soa8_opt \
    --disassemble=trilinos_rattle_jac3x3_det_inv_base \
    --disassemble=trilinos_rattle_jac3x3_det_inv_opt \
    --disassemble=trilinos_rattle_mv_dot_base \
    --disassemble=trilinos_rattle_mv_dot_opt \
    --disassemble=trilinos_rattle_mv_update_base \
    --disassemble=trilinos_rattle_mv_update_opt \
    build/libtrilinos_rattle.so | grep -c '\bud2\b' || true)" -ne 0 ]; then
  echo "ERROR: unexpected ud2 trap in exported kernel!" >&2
  exit 1
fi
g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror \
    -Iinclude c_harness/test_rattle_ffi.cpp -Lbuild -Wl,-rpath,"$ROOT/build" -ltrilinos_rattle -lm \
    -o build/test_rattle_ffi
taskset -c 0 ./build/test_rattle_ffi --oracle-dir oracle --rounds 5
echo "TRILINOS RATTLECAGE ALL GATES PASSED"
