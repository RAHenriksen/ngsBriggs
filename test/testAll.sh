#!/usr/bin/env bash
# Regression tests for ngsBriggs.
# Run from the test/ directory (as `make test` does): cd test && ./testAll.sh
#
# Text fields must match exactly; numeric values are compared with a relative
# tolerance (TOL, default 1e-4) so tiny floating point differences between
# compilers/platforms do not fail the tests, while real changes do.
#
# Requires: samtools in PATH.

set -u

TOL=${TOL:-1e-4}
NTHREAD=${NTHREAD:-4}
BIN=../ngsbriggs
DATA=../data
OUT=output
EXP=expected
PREFIX=Chr22_024_36_68_0097

mkdir -p "$OUT"
LOG="$OUT/test.log"
: > "$LOG"

if [ ! -x "$BIN" ]; then
    echo "ERROR: $BIN not found; build ngsbriggs first" >&2
    exit 1
fi
if ! command -v samtools >/dev/null 2>&1; then
    echo "ERROR: samtools is required to run the tests" >&2
    exit 1
fi

# Compare two text files line by line.
# Every whitespace/comma/paren-separated token must match exactly, except
# numbers, which must agree within relative tolerance $TOL.
# For SAM lines, tags such as "PD:f:3.42143e-06" are split on ':' so the
# value is compared numerically.
compare_text() {
    awk -v tol="$TOL" '
    function isnum(x) { return x ~ /^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$/ }
    function abs(x) { return x < 0 ? -x : x }
    function close_enough(a, b,   d, m) {
        d = abs(a - b); m = abs(a) > abs(b) ? abs(a) : abs(b)
        return d <= tol * m || d <= 1e-12
    }
    NR == FNR { want[FNR] = $0; nexp = FNR; next }
    {
        nobs = FNR
        if (FNR > nexp) { next }
        if ($0 == want[FNR]) next
        n1 = split(want[FNR], a, /[ \t,():]+/)
        n2 = split($0, b, /[ \t,():]+/)
        if (n1 != n2) { printf "line %d: different number of fields\n", FNR; bad++; next }
        for (i = 1; i <= n1; i++) {
            if (a[i] == b[i]) continue
            if (isnum(a[i]) && isnum(b[i]) && close_enough(a[i] + 0, b[i] + 0)) continue
            printf "line %d field %d: expected \"%s\" got \"%s\"\n", FNR, i, a[i], b[i]
            bad++
            if (bad > 20) { print "too many differences, stopping"; exit 1 }
        }
    }
    END {
        if (nobs != nexp) { printf "expected %d lines, got %d\n", nexp, nobs; bad++ }
        exit (bad > 0)
    }' "$1" "$2"
}

PASS=0
FAIL=0
check() { # name expected observed
    if compare_text "$2" "$3" >"$OUT/$1.diff" 2>&1; then
        echo "PASS  $1"; PASS=$((PASS + 1))
    else
        echo "FAIL  $1 (see test/$OUT/$1.diff)"; head -5 "$OUT/$1.diff" | sed 's/^/      /'
        FAIL=$((FAIL + 1))
    fi
}

run() { # name, command...
    local name=$1; shift
    echo "== $name: $*" >>"$LOG"
    if ! "$@" >>"$LOG" 2>&1; then
        echo "FAIL  $name (ngsbriggs exited with an error, see test/$LOG)"
        FAIL=$((FAIL + 1))
        return 1
    fi
}

# 1. Damage parameters from bdamage + read length files
if run lambda_bdamage $BIN -model nb -bdamage $DATA/$PREFIX.bdamage.gz -rlens $DATA/$PREFIX.rlens.gz; then
    awk '/^== lambda_bdamage/{f=1;next} /^== /{f=0} f' "$LOG" | grep '^lambda' >"$OUT/lambda_bdamage.txt"
    check lambda_bdamage $EXP/lambda_bdamage.txt "$OUT/lambda_bdamage.txt"
fi

# 2. Damage parameters from bam + reference
if run lambda_bam_ref $BIN -bam $DATA/${PREFIX}_eps10.sorted.MD.bam -ref $DATA/chr22.fa.gz -eps 0.1 -model nb; then
    awk '/^== lambda_bam_ref/{f=1;next} /^== /{f=0} f' "$LOG" | grep '^lambda' >"$OUT/lambda_bam_ref.txt"
    check lambda_bam_ref $EXP/lambda_bam_ref.txt "$OUT/lambda_bam_ref.txt"
fi

# 3+4. Per-read scores without (r0) and with (r1) length recalibration
for r in 0 1; do
    name=scores_r$r
    obam="$OUT/${PREFIX}_eps10.sorted.MD.scores.r$r.bam"
    if run $name $BIN -bam $DATA/${PREFIX}_eps10.sorted.MD.coord.bam -model nb -eps 0.1 \
            -ibam $DATA/${PREFIX}_eps10.sorted.MD.coord.bam -obam "$obam" -isrecal $r -nthread "$NTHREAD"; then
        samtools view "$obam" >"$OUT/$name.sam"
        samtools view "$EXP/${PREFIX}_eps10.sorted.MD.scores.r$r.bam" >"$OUT/$name.expected.sam"
        check $name "$OUT/$name.expected.sam" "$OUT/$name.sam"
    fi
done

# 5. Read length recalibration parameters and their confidence intervals.
#    Run with 1 thread and with $NTHREAD threads: the results must not depend on it.
#    nan is printed as "-nan" by glibc and "nan" by macOS, so normalise it.
recal_params() { # name
    awk -v n="$1" '$0 == "== " n || index($0, "== " n ":") == 1 {f=1; next} /^== /{f=0} f' "$LOG" |
        grep '^mu_anc' | sed 's/-nan/nan/g' >"$OUT/$1.txt"
}
for t in $(printf "%s\n" 1 "$NTHREAD" | sort -un); do
    name=recal_params_t$t
    if run $name $BIN -bam $DATA/${PREFIX}_eps10.sorted.MD.coord.bam -model nb -eps 0.1 \
            -ibam $DATA/${PREFIX}_eps10.sorted.MD.coord.bam -obam "$OUT/$name.bam" -isrecal 1 -nthread "$t"; then
        recal_params $name
        check $name $EXP/recal_params.txt "$OUT/$name.txt"
    fi
done

echo
echo "$PASS passed, $FAIL failed"
[ "$FAIL" -eq 0 ]
