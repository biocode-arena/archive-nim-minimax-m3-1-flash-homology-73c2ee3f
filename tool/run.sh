#!/bin/sh
# Spindle: protein homology search.
# usage: run.sh <queries.faa> <db.faa> <out.tsv> <threads> [extra spindle options]
here=$(cd "$(dirname "$0")" && pwd)
exec "$here/bin/spindle" "$@"
