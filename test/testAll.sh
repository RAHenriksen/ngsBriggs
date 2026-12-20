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
if run lambda_bdamage $BIN -m nb --bdamage $DATA/$PREFIX.bdamage.gz --rlens $DATA/$PREFIX.rlens.gz; then
    awk '/^== lambda_bdamage/{f=1;next} /^== /{f=0} f' "$LOG" | grep '^lambda' >"$OUT/lambda_bdamage.txt"
    check lambda_bdamage $EXP/lambda_bdamage.txt "$OUT/lambda_bdamage.txt"
fi

# 2. Damage parameters from bam + reference
if run lambda_bam_ref $BIN -f $DATA/chr22.fa.gz -e 0.1 -m nb $DATA/${PREFIX}_eps10.sorted.MD.bam; then
    awk '/^== lambda_bam_ref/{f=1;next} /^== /{f=0} f' "$LOG" | grep '^lambda' >"$OUT/lambda_bam_ref.txt"
    check lambda_bam_ref $EXP/lambda_bam_ref.txt "$OUT/lambda_bam_ref.txt"
fi

# 2b. --write-table and --write-lengths can be read back with --tab and --len
#     and give the same estimates as the bam file they came from.
if run roundtrip_bam $BIN -f $DATA/chr22.fa.gz -e 0.1 -m nb --write-table "$OUT/roundtrip.tab.gz" \
        --write-lengths "$OUT/roundtrip.len.gz" $DATA/${PREFIX}_eps10.sorted.MD.bam &&
   run roundtrip_tab $BIN -e 0.1 -m nb --tab "$OUT/roundtrip.tab.gz" --len "$OUT/roundtrip.len.gz"; then
    for n in roundtrip_bam roundtrip_tab; do
        awk -v n="$n" 'index($0, "== " n ":") == 1 {f=1; next} /^== /{f=0} f' "$LOG" | grep '^lambda' >"$OUT/$n.txt"
    done
    check roundtrip_tab "$OUT/roundtrip_bam.txt" "$OUT/roundtrip_tab.txt"
fi

# 3+4. Per-read scores without (r0) and with (r1) length recalibration
for r in 0 1; do
    name=scores_r$r
    obam="$OUT/${PREFIX}_eps10.sorted.MD.scores.r$r.bam"
    lenopt=; [ $r -eq 1 ] && lenopt=-L
    if run $name $BIN -m nb -e 0.1 -o "$obam" $lenopt -@ "$NTHREAD" $DATA/${PREFIX}_eps10.sorted.MD.coord.bam; then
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
    if run $name $BIN -m nb -e 0.1 -o "$OUT/$name.bam" -L -@ "$t" $DATA/${PREFIX}_eps10.sorted.MD.coord.bam; then
        recal_params $name
        check $name $EXP/recal_params.txt "$OUT/$name.txt"
    fi
done

# 6. Command line errors: a message and a non-zero exit code, never a crash.
cli_error() { # name, arguments...
    local name=$1; shift
    "$BIN" "$@" >"$OUT/$name.out" 2>&1
    local rc=$?
    if [ $rc -eq 1 ] && grep -q '^\[ngsbriggs\]' "$OUT/$name.out"; then
        echo "PASS  $name"; PASS=$((PASS + 1))
    else
        echo "FAIL  $name (exit code $rc, see test/$OUT/$name.out)"; FAIL=$((FAIL + 1))
    fi
}
BAM=$DATA/${PREFIX}_eps10.sorted.MD.bam
cli_error cli_unknown_option --foo 1 "$BAM"
cli_error cli_missing_argument "$BAM" -e
cli_error cli_no_input -m nb
cli_error cli_two_inputs --tab $DATA/mismatch2.txt --len $DATA/len.txt "$BAM"
cli_error cli_tab_without_len --tab $DATA/mismatch2.txt
cli_error cli_bdamage_without_rlens --bdamage $DATA/$PREFIX.bdamage.gz
cli_error cli_bad_model -m x "$BAM"
cli_error cli_bad_contamination -e 1.5 "$BAM"
cli_error cli_bad_threads -@ 0 "$BAM"
cli_error cli_output_without_bam -o "$OUT/x.bam" --tab $DATA/mismatch2.txt --len $DATA/len.txt
cli_error cli_length_model_without_output -L "$BAM"
cli_error cli_missing_reference -f "$OUT/does_not_exist.fa" "$BAM"

echo
echo "$PASS passed, $FAIL failed"
[ "$FAIL" -eq 0 ]
