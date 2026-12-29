#!/usr/bin/env bash
# Redraw the guide's figures (docs/guide/fig/sim_*.png) from simulated genomes.
# Needs ploidyspec and ploidyspec-plots on PATH; about 25 minutes on 4 threads, 2 GB.
# Usage, from the repository root:  bash docs/guide/make_figures.sh [WORKDIR] [THREADS]
set -euo pipefail
repo=$(cd "$(dirname "$0")/../.." && pwd)
work=${1:-$(mktemp -d)}
threads=${2:-4}
fig=$repo/docs/guide/fig
mkdir -p "$work" "$fig"
cd "$work"
for sc in allotetraploid segmental_homeology rediploidized autotetraploid residual_tetrasomy; do
  ploidyspec simulate --scenario "$sc" --outdir sims --seed 3 --chrom-len 10000000
  (cd "sims/$sc" && ploidyspec all --manifest manifest.tsv --outdir out --full --threads "$threads" --cleanup)
done
s=sims
cp $s/allotetraploid/out/matrix/whole_chrom_distance_heatmap.png          "$fig/sim_allo_heatmap.png"
cp $s/allotetraploid/out/matrix/whole_chrom_distance_heatmap_contrast.png "$fig/sim_allo_contrast.png"
cp $s/allotetraploid/out/matrix/k_resolution_diagnostic.png               "$fig/sim_allo_kres.png"
cp $s/allotetraploid/out/homeologs/homeolog_pairs.png                     "$fig/sim_allo_pairs.png"
cp $s/allotetraploid/out/homeologs/homeolog_pairs_reordered_heatmap.png   "$fig/sim_allo_reordered.png"
cp $s/allotetraploid/out/te_subgenomes/painting.png                       "$fig/sim_allo_painting.png"
cp $s/segmental_homeology/out/homeologs/homeology_map.png                 "$fig/sim_segmental_map.png"
cp $s/rediploidized/out/windowed/windowed_chr01_heatmap.png               "$fig/sim_redip_chr01_heatmap.png"
cp $s/rediploidized/out/windowed/windowed_chr02.png                       "$fig/sim_redip_chr02.png"
cp $s/rediploidized/out/windowed/windowed_genome_overview_heatmap.png     "$fig/sim_redip_overview.png"
cp $s/rediploidized/out/rediploidization/fusion_profile_HAP3_chr03.png    "$fig/sim_redip_fusion.png"
cp $s/autotetraploid/out/windowed/windowed_chr04_heatmap.png              "$fig/sim_auto_chr04_heatmap.png"
cp $s/residual_tetrasomy/out/homeologs/windowed_chr01x09.png              "$fig/sim_resid_tracks.png"
echo "figures in $fig (simulations kept in $work)"
