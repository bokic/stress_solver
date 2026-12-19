#!/usr/bin/env bash

set -euo pipefail

if [ "${1:-}" = "--clean" ]; then
    rm -rf build
fi

BUILD_TYPE="${BUILD_TYPE:-Release}"

cmake -B build -DCMAKE_BUILD_TYPE="${BUILD_TYPE}"
cmake --build build --config "${BUILD_TYPE}" --parallel
ctest --test-dir build --output-on-failure
