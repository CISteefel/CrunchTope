#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
compiler="${FC:-gfortran}"
work=$(mktemp -d "${TMPDIR:-/tmp}/LegacyScalarInputReaders.XXXXXX")
echo "Isolated test directory: $work"
for build in debug optimized; do
    echo "===== $build ====="
    mkdir "$work/$build"
    cd "$work/$build"
    if [[ "$build" == debug ]]; then
        flags=(-O0 -g -fcheck=all -Wall -Wextra)
    else
        flags=(-O3)
    fi
    "$compiler" -ffree-line-length-none "${flags[@]}" \
        "$root/Source/crunchtype.F90" "$root/Source/params.F90" \
        "$root/Source/read_par.F90" "$root/Source/read_logical.F90" \
        "$root/Tests/Legacy/TestLegacyScalarInputReaders.F90" \
        -o TestLegacyScalarInputReaders
    ./TestLegacyScalarInputReaders valid
    for mode in missing_real bad_real extra_real null_real repeat_real nan_real \
        overflow_real underflow_real incomplete_exponent duplicate_real \
        missing_logical bad_logical extra_logical duplicate_logical; do
        if ./TestLegacyScalarInputReaders "$mode" < /dev/null > "$mode.log" 2>&1; then
            echo "FAIL: $mode was accepted"
            exit 1
        fi
        if ! grep -q 'CrunchTope input error:' "$mode.log"; then
            echo "FAIL: $mode failed without structured parser diagnostic"
            cat "$mode.log"
            exit 1
        fi
        echo "PASS: rejected $mode"
    done
done
echo "PASS: all scalar reader regressions"
echo "Results: $work"
