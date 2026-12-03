#!/usr/bin/env sh
set -eu

BUILD_DIR="${BUILD_DIR:-build}"
JOBS="${JOBS:-4}"

cmake -S . -B "$BUILD_DIR" -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD_DIR" -j "$JOBS"

(
  cd "$BUILD_DIR"
  ctest --output-on-failure
)

mkdir -p results
printf 'Verification finished. Test logs are in %s/.\n' "$BUILD_DIR"
