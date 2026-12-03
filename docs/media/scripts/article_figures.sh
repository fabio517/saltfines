#!/usr/bin/env bash
# Rasterises, for the documentation, the article figures that reproducibility/reproduce_article.sh
# writes to reproducibility/output/figures/. Run reproduce_article.sh first. Needs pdftoppm (poppler-utils).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
SRC="$ROOT/reproducibility/output/figures"
OUT="$ROOT/docs/media"
for f in regions profiles-v3 skin-v3 mrst-comparison; do
    pdftoppm -png -r 200 -singlefile "$SRC/$f.pdf" "$OUT/article-${f%-v3}"
done
ls -l "$OUT"/article-*.png
