#!/bin/bash
set -euo pipefail
a=$(realpath "$1");b=$(realpath "$2")
for f in compatible_graph_laplacian.raw/{components,edges,independent,rhs,solutions,summary}.csv passive_graph_uniformization.raw/results.csv event_aligned_heat.raw/{trace,summary,independent,field}.csv driven_graph_uniformization.raw/results.csv;do
 cmp "$a/$f" "$b/$f"
 (cd "$a";sha256sum "$f")
done
