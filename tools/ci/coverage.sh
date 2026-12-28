#!/usr/bin/env bash
# Builds the tests with Clang source-based coverage, runs them and reports line and branch
# coverage of the library (src/ and include/). Fails if line coverage drops below MIN_LINES %.
#   tools/ci/coverage.sh            # report; HTML in build-cov/html
# Tools: llvm-profdata / llvm-cov from PATH, xcrun on macOS, or LLVM_PROFDATA / LLVM_COV.
set -euo pipefail
cd "$(dirname "$0")/../.."
MIN_LINES=${MIN_LINES:-95}
if [[ -z "${LLVM_COV:-}" ]]; then
    if command -v xcrun > /dev/null; then
        LLVM_PROFDATA="xcrun llvm-profdata"; LLVM_COV="xcrun llvm-cov"
    else
        LLVM_PROFDATA=llvm-profdata; LLVM_COV=llvm-cov
    fi
fi
cmake -S . -B build-cov -DCMAKE_BUILD_TYPE=Debug -DFUSION_COVERAGE=ON > /dev/null
cmake --build build-cov --target fusion_tests -j 4
rm -f build-cov/*.profraw
LLVM_PROFILE_FILE=build-cov/tests.profraw build-cov/fusion_tests
$LLVM_PROFDATA merge -o build-cov/tests.profdata build-cov/tests.profraw
$LLVM_COV report build-cov/fusion_tests -instr-profile=build-cov/tests.profdata "$PWD/src" "$PWD/include"
$LLVM_COV show build-cov/fusion_tests -instr-profile=build-cov/tests.profdata "$PWD/src" "$PWD/include" \
    -format=html -output-dir=build-cov/html > /dev/null
lines=$($LLVM_COV report build-cov/fusion_tests -instr-profile=build-cov/tests.profdata "$PWD/src" "$PWD/include" \
        | awk '/^TOTAL/ {print $10}' | tr -d '%')
echo "line coverage: ${lines}% (minimum ${MIN_LINES}%)"
awk -v l="$lines" -v m="$MIN_LINES" 'BEGIN { exit !(l >= m) }'
