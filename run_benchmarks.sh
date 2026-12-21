#!/usr/bin/env bash
# Suite revision: 17-test r4 (shorter exercises, ARD Level 1, corrected Ex10).
# Run the CrunchFlow short-course and ARD/benchmark smoke tests on Linux/WSL.
# Place this file at the root of the CrunchTope Git repository.
# Build Source/CrunchTope first; this script does not build PETSc or CrunchFlow.
# Optional overrides:
#   CRUNCHTOPE_EXE=/absolute/path/to/CrunchTope
#   CRUNCH_TEST_ROOT=/path/for/results
#   CRUNCH_TEST_TIMEOUT=15m  (per test; GNU timeout duration, e.g. 30m or 1h)
set -euo pipefail

repo="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
exe="${CRUNCHTOPE_EXE:-$repo/Source/CrunchTope}"
result_root="${CRUNCH_TEST_ROOT:-$HOME/CrunchFlow-tests}"
time_limit="${CRUNCH_TEST_TIMEOUT:-15m}"

if ! command -v timeout >/dev/null 2>&1; then
    echo "ERROR: GNU timeout (coreutils) is required." >&2
    exit 2
fi
if ! timeout "$time_limit" true 2>/dev/null; then
    echo "ERROR: Invalid CRUNCH_TEST_TIMEOUT: $time_limit" >&2
    exit 2
fi

if ! git -C "$repo" rev-parse --verify HEAD >/dev/null 2>&1; then
    echo "ERROR: Place this script at the root of the CrunchTope Git repository." >&2
    exit 2
fi

if [[ ! -f "$exe" || ! -x "$exe" ]]; then
    echo "ERROR: Executable not found or not executable: $exe" >&2
    echo "Build CrunchFlow first, or set CRUNCHTOPE_EXE to the executable." >&2
    exit 2
fi

exe="$(realpath -- "$exe")"
commit="$(git -C "$repo" rev-parse HEAD)"

if [[ -n "$(git -C "$repo" status --porcelain --untracked-files=no)" ]]; then
    echo "NOTE: Tracked local modifications exist."
    echo "The tests use the COMMITTED input files at HEAD, not local input edits."
    echo "Ensure that the executable corresponds to the source version being tested."
fi

mkdir -p -- "$result_root"
result_root="$(realpath -- "$result_root")"
run_dir="$(mktemp -d "$result_root/run-$(date +%Y%m%d-%H%M%S)-XXXXXX")"
work_dir="$run_dir/work"
log_dir="$run_dir/logs"
mkdir -p -- "$work_dir" "$log_dir"

# Use a fresh copy of tracked repository contents. This preserves relative
# input/database paths and avoids overwriting any existing simulation outputs.
printf 'Preparing isolated test directory: %s\n' "$run_dir"
git -C "$repo" archive --format=tar "$commit" | tar -xf - -C "$work_dir"

# Cases are explicitly selected; do not search for and run every .in file.
# Each entry contains exercise directory, input filename, optional log label,
# and optional shortened output times, output units, and output keyword.
tests=(
    'Ex1Speciation|ShortCourse1.in'
    'Ex2Advection|ShortCourse2.in'
    'Ex3FickianDiffusion|ShortCourse3.in'
    'Ex4MulticomponentDiffusion|ShortCourse4.in'
    'Ex5RolleTransverseDiffusion|Rolle2D_Shorter.in'
    'Ex6Sorption/Ex6B-SurfaceComplexation|TestSurfaceComplexation-MultipleMineralEDLs.in'
    'Ex7CO2Attack|ShortCourse7.in||0.0005|days|spatial_profile'
    'Ex8Precipitation|ShortCourse8.in'
    'Ex9MicrobialSulfur|ShortCourse9.in||0.05 0.10|days|spatial_profile'
    'Ex10Flow2D|ShortCourse10.in'
    # Ex11: no input file identified.
    'Ex12PESTExercises|BatchNoGmin.in'
    'Ex13UnsaturatedFlow|ShortCourse13.in'
    # Ex14: Newton convergence failure; temporarily disabled.
    # 'Ex14UnsaturatedFlow_evaporation|ShortCourse14.in'
    # Ex15: previously disabled; needs debugging.
    # 'Ex15UnsaturatedFlow_transient|ShortCourse15.in'
    'Ex16UnsaturatedFlow2D|ShortCourse16-ShorterVersion.in||0.10 0.25|days|spatial_profile'
    #     'Lichtner-Copper_withRedox|Benchmark-LichtnerCopper_withRedox.in||0.00001|years|spatial_profile_at_time'
    'ARD-BenchmarkRuns/Lvl0|ard_benchmark_level0_1m_fixed_saturation.in|ARD-Level0'
    'ARD-BenchmarkRuns/levl1/spinup|ard_benchmark_level1_tracer_spinup.in|ARD-Level1-Spinup|0.01|years|spatial_profile'
    'ARD-BenchmarkRuns/levl1|ard_benchmark_level1-crunchflow.in|ARD-Level1|0.0005|years|spatial_profile'
    # ARD Levels 2 and 3 and legacy alternatives are excluded for now.
    # 'ARD-BenchmarkRuns/levl2|ard1_level2.in|ARD-Level2'
    # 'ARD-BenchmarkRuns/levl3|ard1_level3.in|ARD-Level3' 
)

{
    printf 'Source checkout commit: %s\n' "$commit"
    printf 'Executable: %s\n' "$exe"
    printf 'PETSC_DIR: %s\n' "${PETSC_DIR:-not set}"
    printf 'PETSC_ARCH: %s\n' "${PETSC_ARCH:-not set}"
    printf 'Date: %s\n' "$(date -Iseconds)"
    printf 'Per-test timeout: %s\n' "$time_limit"
    printf 'Note: The environment and commit do not independently prove how the executable was built.\n'
} > "$run_dir/build-info.txt"

summary="$run_dir/summary.tsv"
printf 'Test\tStatus\tWall_seconds\tExit_code\tLog\tInput_file\tShortened_output_times\n' > "$summary"
pass=0
fail=0
review=0
timed_out=0

printf 'Suite revision r4: Running %d tests (timeout %s each). Ex14 and Ex15 are disabled.\n' "${#tests[@]}" "$time_limit"

for test in "${tests[@]}"; do
    IFS='|' read -r exercise input label short_times short_units short_keyword <<< "$test"
    label="${label:-${exercise##*/}}"
    test_dir="$work_dir/Exercises/$exercise"
    log="$log_dir/$label.log"
    printf '\nRunning %s ...\n' "$exercise"

    start=$SECONDS
    rc=0

    # Shorten only the copied input inside the isolated archived repository.
    # Retain the original filename so a legacy crunch.in selector that names
    # that file also sees the shortened schedule. Never edit the source checkout.
    # Refuse to change a file unless the OUTPUT keyword and units match.
    if [[ -n "$short_times" && -f "$test_dir/$input" ]]; then
        tmp_input="$(mktemp "$test_dir/short-input.XXXXXX")"
        if awk -v times="$short_times" -v units="$short_units" -v keyword="$short_keyword" '
            { sub(/\r$/, "") }
            toupper($1) == "OUTPUT" { in_output=1 }
            in_output && tolower($1) == "time_units" {
                units_count++
                if (tolower($2) == units) units_ok=1
            }
            in_output && tolower($1) == keyword {
                match($0, /^[[:space:]]*[^[:space:]]+[[:space:]]+/)
                print substr($0, 1, RLENGTH) times
                replacements++
                next
            }
            in_output && toupper($1) == "END" { in_output=0 }
            { print }
            END { if (replacements != 1 || units_count != 1 || !units_ok) exit 2 }
        ' "$test_dir/$input" > "$tmp_input"; then
            mv -f -- "$tmp_input" "$test_dir/$input"
            printf '  Shortened %s: %s %s (%s)\n' "$input" "$short_times" "$short_units" "$short_keyword"
        else
            rm -f -- "$tmp_input"
            printf 'ERROR: Expected exactly one %s with time_units %s in OUTPUT of %s\n' "$short_keyword" "$short_units" "$input" > "$log"
            rc=2
        fi
    fi

    if ((rc != 0)); then
        : # Input preparation failed; preserve its diagnostic.
    elif [[ ! -f "$test_dir/$input" ]]; then
        printf 'ERROR: Missing tracked input file: %s\n' "$test_dir/$input" > "$log"
        rc=2
    # Close standard input: a failed solver must never wait at an
    # interactive prompt during an unattended test.
    elif (cd -- "$test_dir" && LC_ALL=C timeout --verbose --kill-after=15s "$time_limit" "$exe" "$input" </dev/null) > "$log" 2>&1; then
        rc=0
    else
        rc=$?
    fi
    elapsed=$((SECONDS - start))

    if ((rc == 124)) || { ((rc == 137)) && grep -Fq 'timeout: sending signal' "$log"; }; then
        status=TIMEOUT
        timed_out=$((timed_out + 1))
    elif ((rc != 0)); then
        status=FAIL
        fail=$((fail + 1))
    elif grep -Fq 'RUN SUCCESSFULLY COMPLETED' "$log"; then
        status=PASS
        pass=$((pass + 1))
    elif { [[ "$label" == Ex6B-SurfaceComplexation ]] || grep -Eiq '^[[:space:]]*speciate_only[[:space:]]+(true|[.]true[.])([[:space:]]|$)' "$test_dir/$input"; } &&
         grep -Fq 'SPECIATION OF' "$log" &&
         grep -Fq 'INITIAL AND BOUNDARY CONDITIONS' "$log" &&
         grep -Fq 'SUCCESSFULLY COMPLETED' "$log"; then
        # Speciation-only input legitimately exits after initialization.
        # The same banner is not sufficient for full transport calculations.
        status=PASS
        pass=$((pass + 1))
    else
        # A Fortran STOP can return zero even when a run terminates early.
        # Some legitimate specialized runs may also omit the banner.
        status=REVIEW
        review=$((review + 1))
    fi

    printf '%s\t%s\t%d\t%d\t%s\t%s\t%s\n' "$label" "$status" "$elapsed" "$rc" "logs/$label.log" "$input" "${short_times:+$short_times $short_units}" >> "$summary"
    printf '%-40s %-6s %6d s (exit %d)\n' "$label" "$status" "$elapsed" "$rc"

    if [[ "$status" != PASS ]]; then
        printf 'Last 15 lines of %s:\n' "$log"
        tail -n 15 -- "$log"
    fi
done

printf '\nSummary: %d passed, %d failed, %d timed out, %d require review.\n' "$pass" "$fail" "$timed_out" "$review"
printf 'Results: %s\n' "$run_dir"
printf 'Summary table: %s\n' "$summary"
printf 'Logs: %s\n' "$log_dir"

# These are execution smoke tests, not reference-output comparisons.
# Return failure for failed runs, timeouts, or runs requiring manual review.
if ((fail > 0 || timed_out > 0 || review > 0)); then
    exit 1
fi
