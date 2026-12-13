#!/usr/bin/env bash
# Copy the paper figures and tables to the Overleaf clone. Run from anywhere;
# the Overleaf clone can be given as the first argument. Only copies: committing
# and pushing the Overleaf repo is left to you. The figure list below is also
# the list of what belongs in figs/ (run-all.sh warns about anything else).
set -euo pipefail
cd "$(dirname "$0")"
dest="${1:-$HOME/src/seesaw-overleaf}"
figs=(
  case-study-maps
  case-study-seesaw
  case-study-seesaw-bc-trawl-coverage
  self-tests
  self-test-stability
  gradient-mechanism
  norway-full-coverage
  sampling-designs
  sampling-designs-nwfsc
  prior-sensitivity-densities
  prior-sensitivity-indexes
  gradient-grid
  timing
)
for f in "${figs[@]}"; do
  cp -v "figs/$f.pdf" "$dest/figs/"
done
tables=(
  species
  values
)
mkdir -p "$dest/tables"
for t in "${tables[@]}"; do
  cp -v "tables/$t.tex" "$dest/tables/"
done
