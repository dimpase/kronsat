#!/bin/sh
# Run from the directory that contains check_S72.g.
# GAP may be set to the path of the GAP executable.
set -eu
workers=${1:-6}
case "$workers" in ''|*[!0-9]*|0|0*) echo "Usage: sh run-gap.sh [positive integer]" >&2; exit 2;; esac
gap=${GAP:-gap}
work=$(mktemp -d ./gap72.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
pids=""
i=1
while [ "$i" -le "$workers" ]; do
  "$gap" -q -A -b -T -m 248m -o 850m -c "
    S72Worker:=true;
    Read(\"check_S72.g\");
    answer:=Check72(Jobs72($i,$workers));
    PrintTo(\"$work/p$i\",\"return \",answer,\";\\n\");
    QUIT;" </dev/null >"$work/log$i" 2>&1 &
  pids="$pids $!"
  i=$((i+1))
done
status=0
for pid in $pids; do wait "$pid" || status=1; done
i=1
while [ "$i" -le "$workers" ]; do
  if [ ! -s "$work/p$i" ] || [ -s "$work/log$i" ]; then
    cat "$work/log$i" >&2
    if [ ! -s "$work/p$i" ]; then status=1; fi
  fi
  i=$((i+1))
done
if [ "$status" -ne 0 ]; then echo "A GAP worker failed." >&2; exit 1; fi
"$gap" -q -A -b -T -x 2048 -c "
  S72Worker:=true;
  Read(\"check_S72.g\");
  Report72(List([1..$workers],i->ReadAsFunction(Concatenation(\"$work/p\",String(i)))()));
  QUIT;" </dev/null >"$work/output"
grep -q '^Verified f' "$work/output" || { cat "$work/output" >&2; exit 1; }
cat "$work/output"
