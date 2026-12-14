#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS.txt
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export PYTHONDONTWRITEBYTECODE=1
(cd 404; python3 independent404.py even_258_512.csv >"$work/404-direct"; cmp direct404.log "$work/404-direct"; python3 paired404.py even_258_512.csv >"$work/404-pair"; cmp paired404.log "$work/404-pair")
(cd 1095; python3 verify1095_packing.py >"$work/1095"; cmp verify1095_packing.txt "$work/1095")
(cd 1063; python3 check.py >"$work/1063"; tail -n 4 "$work/1063")
for nm in 3 4; do
 (cd 1093; python3 "verify$nm"_independent.py >"$work/1093-$nm"; cmp "verify$nm"_independent.log "$work/1093-$nm")
done
(cd 393; sha256sum -c checksums.sha256)
echo 'Fast offline replay passed. For larger searches and exact exclusion replay, see the per-problem notes.'
