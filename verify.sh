#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

run_tamper_suite() {
    local passed=0
    local total=0
    local tampers
    local tmpdir
    local npar
    tmpdir="$(mktemp -d)"
    trap 'rm -rf "$tmpdir"' RETURN
    mapfile -t tampers < <(python3 -B "$ROOT/src/audit_pc13862.py" --list-tampers)
    npar="${TAMPER_NPAR:-$(python3 -c 'import os; print(max(1, min(8, os.cpu_count() or 1)))')}"
    local tomp="${TAMPER_OMP:-1}"
    total="${#tampers[@]}"
    local active=0
    for t in "${tampers[@]}"; do
        (
            if SOLVE_OMP_THREADS="$tomp" python3 -B "$ROOT/src/audit_pc13862.py" --tamper "$t" >/dev/null 2>"$tmpdir/$t.err"; then
                echo "UNEXPECTED_PASS" > "$tmpdir/$t.res"
            elif grep -q "^FAIL:" "$tmpdir/$t.err"; then
                echo "REJECTED" > "$tmpdir/$t.res"
            else
                echo "UNEXPECTED_CRASH" > "$tmpdir/$t.res"
            fi
        ) &
        active=$((active + 1))
        if (( active >= npar )); then
            wait -n || true
            active=$((active - 1))
        fi
    done
    wait
    for t in "${tampers[@]}"; do
        local res
        res="$(cat "$tmpdir/$t.res")"
        if [[ "$res" != "REJECTED" ]]; then
            echo "TAMPER_FAIL: $t -> $res" >&2
            cat "$tmpdir/$t.err" >&2 || true
            exit 1
        fi
        passed=$((passed + 1))
        echo "TAMPER_REJECTED: $t ($(head -n 1 "$tmpdir/$t.err"))"
    done
    echo "TAMPER_TESTS_REJECTED=${passed}/${total}"
}

if [[ "${1:-}" == "--tamper" ]]; then
    run_tamper_suite
    exit 0
fi

python3 -B "$ROOT/src/audit_pc13862.py" "$@"
