#!/usr/bin/env bash
# Run all twenty-one standalone verifiers, one per folder, and print a PASS table.
#
#   bash verify_all.sh
#
# Exit 0 iff all twenty-one pass. Requires python3, plus gcc for folders 06, 07,
# 16, and 18, and g++ for folder 11.
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

NAMES=(
  "01-capset-capacity"
  "02-erdos-gyarfas-f6"
  "03-erdos-11-counterexamples"
  "04-quantum-gf25-tcount"
  "05-schur-S8"
  "06-hales-jewett"
  "07-bgw-constant-tao16"
  "08-mseq-degree-discrepancy"
  "09-behrend-3ap-constant"
  "10-vdw-3ap-colorings"
  "11-graham-rearrangement-p61"
  "12-fp-reducible-lifting-sets"
  "13-no-three-in-line-3d"
  "14-berkovich-dhar-counterexample"
  "15-stanley-jucys-murphy-snf"
  "16-no-three-in-line-2d-c98"
  "17-behrend-apex-notch-25857"
  "18-fourier-extremal-c97"
  "19-shannon-capacity-c7"
  "20-erdos-discrepancy-c3"
  "21-lonely-runner-p37-m703"
  "22-stanley-snf-theorem-r-and-grinberg-gt"
  "23-romanoff-constant-c45"
  "24-sign-uncertainty-c93"
  "25-brun-constant-c81"
  "26-zhang-zagier-c82"
  "27-smyth-trace-c86"
)

TIMES=()
TOTAL_T0=$SECONDS
FAILED=0

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

for d in "${NAMES[@]}"; do
  printf '%-28s ' "RUN  $d"
  t0=$SECONDS
  ( cd "$ROOT/$d" && python3 verify.py ) >"$TMPDIR/verify_${d}.log" 2>&1 || FAILED=1
  dt=$(( SECONDS - t0 ))
  TIMES+=("$dt")
  if [[ $FAILED -eq 1 ]]; then
    echo "FAIL (${dt}s)"
    echo "----- last 40 lines of $d -----"
    tail -40 "$TMPDIR/verify_${d}.log" || true
    echo "-------------------------------"
    break
  fi
  echo "ok (${dt}s)"
done

TOTAL=$(( SECONDS - TOTAL_T0 ))

echo
if [[ $FAILED -ne 0 ]]; then
  echo "RESULT: FAIL — stopped at the first failing verifier."
  exit 1
fi

echo "===================== verify_all.sh: PASS ====================="
printf '%-4s %-28s %10s\n' "#" "folder" "seconds"
printf '%-4s %-28s %10s\n' "--" "------" "-------"
i=0
for d in "${NAMES[@]}"; do
  i=$((i + 1))
  printf '%-4s %-28s %10s\n' "$i" "$d" "${TIMES[$((i-1))]}"
done
printf '%-4s %-28s %10s\n' "--" "------" "-------"
printf '%-4s %-28s %10s\n' "" "TOTAL" "$TOTAL"
echo "result: ${#NAMES[@]}/${#NAMES[@]} PASS"
