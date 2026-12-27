#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
export RATTLE_BAZEL_DISK_CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"

bazel test --disk_cache="$RATTLE_BAZEL_DISK_CACHE" --jobs=2 --nocache_test_results //base/... //opt/...
bazel build --disk_cache="$RATTLE_BAZEL_DISK_CACHE" --jobs=2 //:euc_bridge //:libeuc_rattle.so

mkdir -p build
cp -f bazel-bin/libeuc_rattle.so build/libeuc_rattle.so

cc -O3 -std=c11 -fno-fast-math -ffp-contract=off -Wall -Wextra \
  -Iinclude harness/test_rattle_ffi.c \
  -Lbuild -Wl,-rpath,"$PWD/build" -leuc_rattle -lm \
  -o build/test_rattle_ffi
taskset -c 0 build/test_rattle_ffi
