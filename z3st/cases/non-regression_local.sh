#!/bin/bash
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST local non-regression suite
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Author: Giovanni Zullo
# Date  : 2026-06-11
#
# Membership is discovered: every directory under
# cases/ that has both an Allrun and a blessed output/non-regression_gold.json
# is part of the local suite. sandbox/ is never scanned (explicitly
# unprotected work lives there). Exceptions go in suite_exclude.txt,
# one case per line, with a reason as a trailing comment.
#
# Usage:
#   ./non-regression_local.sh            run the discovered suite
#   ./non-regression_local.sh --list     print the discovered case set and exit
#   ./non-regression_local.sh PATH...    run only the cases named by PATH or
#                                        below it (paths relative to cases/,
#                                        discovery rules and exclusions still
#                                        apply), e.g. verification/thermal or
#                                        regression/pwr_rod_2D
#   ./non-regression_local.sh --list PATH...   print that selection and exit
#
# The verdicts go to non-regression_summary.txt. A run restricted by PATH
# writes non-regression_summary_<PATH>.txt instead (slashes replaced by
# underscores, several paths joined by "+", or "selection" when that name
# would be longer than 120 characters), so that it does not overwrite
# the summary of the whole suite. The summary ends with the count of passed
# and failed cases per directory.
#
# A case fails if Allrun exits non-zero, if output/non-regression.json is
# missing afterwards, or if its "summary" or "regression" verdict is FAIL.
# The script exits non-zero if any case failed.
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

# Single-threaded BLAS: a multithreaded reduction under MUMPS is not
# reproducible, and shrink_fit_disk moved by ~1e-5 between identical runs.
# Override by setting the variables before the call.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"

ROOT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
EXCLUDE_FILE="${ROOT_DIR}/suite_exclude.txt"
SUMMARY_FILE="${ROOT_DIR}/non-regression_summary.txt"

# --.. ..- .-.. .-.. --- discovery --.. ..- .-.. .-.. ---
mapfile -t DISCOVERED < <(
    find "$ROOT_DIR" -type d -name sandbox -prune -o -type f -name Allrun -printf '%h\n' \
    | while read -r d; do
          [[ -f "$d/output/non-regression_gold.json" ]] && echo "${d#"$ROOT_DIR"/}"
      done | sort
)

# exclusions (strip blank lines and comments; first whitespace-separated field)
declare -A EXCLUDED
if [[ -f "$EXCLUDE_FILE" ]]; then
    while read -r entry _; do
        [[ -z "$entry" || "$entry" == \#* ]] && continue
        EXCLUDED["$entry"]=1
    done < "$EXCLUDE_FILE"
fi

CASES=()
SKIPPED=()
for c in "${DISCOVERED[@]}"; do
    if [[ -n "${EXCLUDED[$c]:-}" ]]; then SKIPPED+=("$c"); else CASES+=("$c"); fi
done

# arguments: --list and the optional paths
LIST=""
WANTED=()
for arg in "$@"; do
    if [[ "$arg" == "--list" ]]; then LIST=1; else WANTED+=("${arg%/}"); fi
done

# optional filter: a case is kept if it is one of the paths or lies below one
if [[ ${#WANTED[@]} -gt 0 ]]; then
    FILTERED=()
    for c in "${CASES[@]}"; do
        for want in "${WANTED[@]}"; do
            [[ "$c" == "$want" || "$c" == "$want"/* ]] && { FILTERED+=("$c"); break; }
        done
    done
    for want in "${WANTED[@]}"; do
        hit=""
        for c in "${FILTERED[@]}"; do [[ "$c" == "$want" || "$c" == "$want"/* ]] && { hit=1; break; }; done
        [[ -z "$hit" ]] && echo "(!) '$want' matches no case of the discovered suite (no Allrun+gold, excluded, or misspelled)."
    done
    CASES=("${FILTERED[@]}")
    name=$(IFS=+; echo "${WANTED[*]}")
    # a file name holds 255 bytes: a long selection gets a fixed name
    [[ ${#name} -gt 120 ]] && name="selection"
    SUMMARY_FILE="${ROOT_DIR}/non-regression_summary_${name//\//_}.txt"
fi

if [[ -n "$LIST" ]]; then
    echo "Discovered suite (${#CASES[@]} cases):"
    printf '  %s\n' "${CASES[@]}"
    if [[ ${#SKIPPED[@]} -gt 0 ]]; then
        echo "Excluded by ${EXCLUDE_FILE##*/} (${#SKIPPED[@]}):"
        printf '  %s\n' "${SKIPPED[@]}"
    fi
    exit 0
fi

echo "--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---"
echo "Z3ST - Automated non-regression suite (discovery-based)"
echo "--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---"
echo "Root directory : ${ROOT_DIR}"
echo "Cases (${#CASES[@]}):"
printf '  - %s\n' "${CASES[@]}"
if [[ ${#SKIPPED[@]} -gt 0 ]]; then
    echo "Excluded (${#SKIPPED[@]}):"
    printf '  - %s\n' "${SKIPPED[@]}"
fi
echo ""

echo "Z3ST non-regression summary - $(date)" > "$SUMMARY_FILE"
echo "--.. ..- .-.. .-.. -----.. ..- .-.. .-.. -----.. ..- .-.. .-.. ---" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"

global_status=0

# Per-directory counts. The directory of a case is its first two path
# components, or the first one for a case directly below it (regression/x).
declare -A GROUP_OK GROUP_FAIL
group_of() {
    local IFS=/
    read -r -a parts <<< "$1"
    if [[ ${#parts[@]} -le 2 ]]; then echo "${parts[0]}"; else echo "${parts[0]}/${parts[1]}"; fi
}

for case_name in "${CASES[@]}"; do
    case_dir="${ROOT_DIR}/${case_name}"

    echo "--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---"
    echo "Running case: $case_name"
    echo "--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---"

    group=$(group_of "$case_name")
    cd "$case_dir" || { global_status=1; GROUP_FAIL[$group]=$(( ${GROUP_FAIL[$group]:-0} + 1 )); continue; }

    chmod +x Allrun Allclean 2>/dev/null
    [[ -x ./Allclean ]] && ./Allclean

    start_time=$(date +%s)
    ./Allrun
    exit_code=$?
    end_time=$(date +%s)
    elapsed=$((end_time - start_time))

    run_status="OK"
    [[ $exit_code -ne 0 ]] && run_status="FAIL (exit ${exit_code})"

    if [[ -f "output/non-regression.json" ]]; then
        summary_status=$(grep -o '"summary": *"[^"]*"' output/non-regression.json | head -1 | cut -d'"' -f4)
        regression_status=$(grep -o '"regression": *"[^"]*"' output/non-regression.json | head -1 | cut -d'"' -f4)
    else
        summary_status="MISSING non-regression.json"
        regression_status=""
    fi

    case_status="OK"
    # A case is discovered only because it has a blessed gold, so the regression
    # check must have run and passed. An empty verdict counts as a failure.
    if [[ $exit_code -ne 0 || "$summary_status" != "PASS" || "$regression_status" != "PASS" ]]; then
        case_status="FAIL"
        global_status=1
        GROUP_FAIL[$group]=$(( ${GROUP_FAIL[$group]:-0} + 1 ))
    else
        GROUP_OK[$group]=$(( ${GROUP_OK[$group]:-0} + 1 ))
    fi

    {
        echo "Case: $case_name [${case_status}]"
        printf "  %-15s : %s\n" "Run" "$run_status"
        printf "  %-15s : %s\n" "Non-regression" "$summary_status"
        printf "  %-15s : %s\n" "Gold regression" \
               "${regression_status:-MISSING (gold absent — check never ran)}"
        printf "  %-15s : %ss\n" "Time" "$elapsed"
        echo ""
    } | tee -a "$SUMMARY_FILE"

    cd "$ROOT_DIR" || exit 1
done

{
    echo "Per directory (passed / failed):"
    for group in $(printf '%s\n' "${!GROUP_OK[@]}" "${!GROUP_FAIL[@]}" | sort -u); do
        printf "  %-28s %3d / %d\n" "$group" "${GROUP_OK[$group]:-0}" "${GROUP_FAIL[$group]:-0}"
    done
} | tee -a "$SUMMARY_FILE"

echo ""
echo "--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---"
if [[ $global_status -eq 0 ]]; then
    echo " All ${#CASES[@]} cases PASSED."
else
    echo " FAILURES detected - see ${SUMMARY_FILE}"
fi
echo "--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---"

exit $global_status
