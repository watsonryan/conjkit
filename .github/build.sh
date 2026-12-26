#!/usr/bin/env bash
## @file build.sh
# @brief Report compiler and linker failures in the GitHub check summary.
# @author Watson
set -euo pipefail
log="${RUNNER_TEMP}/conjkit-build.log"
if cmake --build "$@" 2>&1 | tee "$log"; then
  exit 0
fi

# Surface the first diagnostics even when a long parallel build truncates the log.
while IFS= read -r line; do
  line=${line//%/%25}
  echo "::error::${line//$'\r'/%0D}"
done < <(grep -Em 6 'error:|undefined reference|undefined symbol|Assertion .* failed|PLEASE submit a bug report' "$log")
exit 1
