#!/usr/bin/env bash
# SPDX-License-Identifier: LGPL-2.1-or-later
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
RATTLE_DSP="${RATTLE_DSP:-$HOME/rattle}"
cd "$ROOT"
mkdir -p "$ROOT/build"
if [ -f "$ROOT/oracle/gen_oracle.cpp" ] && [ -f "$ROOT/oracle/SHA256SUMS.txt" ]; then
  MISSING_ORACLE=0
  while read -r _ fname; do
    if [ -n "$fname" ] && [ ! -f "$ROOT/oracle/$fname" ]; then
      MISSING_ORACLE=1
      break
    fi
  done < "$ROOT/oracle/SHA256SUMS.txt"
  if [ "$MISSING_ORACLE" -eq 1 ]; then
    echo "Generating missing oracle fixtures from oracle/gen_oracle.cpp..."
    g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off \
        "$ROOT/oracle/gen_oracle.cpp" -lm -o "$ROOT/build/gen_oracle"
    "$ROOT/build/gen_oracle" "$ROOT/oracle"
  fi
fi
mkdir -p build
bazel test --override_module=rattle="$RATTLE_DSP/rattle" --override_module=rattle_dsp_proofs="$RATTLE_DSP/proofs" --disk_cache="$CACHE" --nocache_test_results //trilinos_kernels:all
bazel build --override_module=rattle="$RATTLE_DSP/rattle" --override_module=rattle_dsp_proofs="$RATTLE_DSP/proofs" --disk_cache="$CACHE" //:trilinos_bridge //:libtrilinos_rattle.so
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
