#!/usr/bin/env bash
# Submit golden cases for one arm as LSF jobs (bq), one job per case.
# usage: dev/golden/submit.sh ARM [CASE ...]     (default: every case)
# Runs from the frozen harness copy in $GOLDEN/harness (refreshed by freeze.sh),
# never from the repo, so editing the repo cannot change a queued job.
set -euo pipefail
GOLDEN=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
H=$GOLDEN/harness
arm=$1; shift
mkdir -p "$GOLDEN/runs/$arm"
cd "$GOLDEN"
python3 "$H/cases.py" | while IFS=$'\t' read -r name mem threads hours manifest args; do
    if [ $# -gt 0 ] && [[ " $* " != *" $name "* ]]; then continue; fi
    bq -m "$mem" -n "$threads" -t "$hours" -J "golden.$arm.$name" \
       -l 'samtools/1.20--h50ea8bc_0' -- \
       "export TMPDIR=/tmp; python3 $H/run_case.py $arm $name" >> "$GOLDEN/runs/$arm/jobs.txt"
done
echo "submitted: $(wc -l < "$GOLDEN/runs/$arm/jobs.txt") job ids in $GOLDEN/runs/$arm/jobs.txt"
