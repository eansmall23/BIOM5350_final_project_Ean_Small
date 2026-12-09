#!/usr/bin/env bash
# Run the whole VHH paratope / BSA pipeline, or selected steps.
#
#   ./run_pipeline.sh                 # every step (ChimeraX only if found)
#   ./run_pipeline.sh bsa plots       # just these steps, in pipeline order
#
# Steps (in order):
#   fetch      SAbDab selection, structure download, IMGT numbering
#   superpose  framework superposition + QC
#   bsa        antigen pairing, buried surface area, region ranking
#   sequence   UMAP/PCA sequence embedding
#   plots      ggplot2 figures (panels c-h)
#   render     PyMOL structure renders + workflow schematic (panel a, h)
#   chimerax   ChimeraX sessions (panel b, h)          [needs ChimeraX: ./install_chimerax.sh]
#   figure     copy every panel's files into results/figure/
#
# Settings (environment variables):
#   SUMMARY=data/sd_summary.tsv  SAbDab single-domain summary (snapshot used
#                                in the paper; download a fresh one with
#                                ./run_pipeline.sh --fresh-summary)
#   SKIP_DOWNLOAD=1              reuse results/cif from a previous run
#   BSA_PALETTE=spectral_mixed   colour scheme (src/bsa_palettes.py)
#   EXAMPLES="3g9a_B 8h5u_B 9fww_B 8k33_B"   complexes in panel h
#   PYTHON, PYMOL, RSCRIPT, CHIMERAX         executables (default: on PATH;
#                                ChimeraX is also looked for in /Applications)
#   SSL_CERT_FILE                CA bundle, if behind a TLS-inspecting proxy
set -euo pipefail
cd "$(dirname "$0")"

# Prefer the active conda environment's own tools: other installs earlier on
# PATH (e.g. a system R in /usr/local/bin) would otherwise shadow them.
ENVBIN=${CONDA_PREFIX:+$CONDA_PREFIX/bin}
pick() { if [ -n "$ENVBIN" ] && [ -x "$ENVBIN/$1" ]; then echo "$ENVBIN/$1"; else echo "$1"; fi; }
PYTHON=${PYTHON:-$(pick python)}
PYMOL=${PYMOL:-$(pick pymol)}
RSCRIPT=${RSCRIPT:-$(pick Rscript)}
SUMMARY=${SUMMARY:-data/sd_summary.tsv}
EXAMPLES=${EXAMPLES:-"3g9a_B 8h5u_B 9fww_B 8k33_B"}
export PYTHONDONTWRITEBYTECODE=1
if [ -z "${CHIMERAX:-}" ]; then
  CHIMERAX=$(command -v ChimeraX 2>/dev/null || command -v chimerax 2>/dev/null ||
    ls -d /Applications/ChimeraX*.app/Contents/bin/ChimeraX "$HOME"/Applications/ChimeraX*.app/Contents/bin/ChimeraX 2>/dev/null | tail -1 || true)
fi

ALL_STEPS="fetch superpose bsa sequence plots render chimerax figure"
if [ "${1:-}" = "--fresh-summary" ]; then
  shift
  SUMMARY=data/sd_summary_$(date +%Y-%m-%d).tsv
  echo "== downloading current SAbDab single-domain summary -> $SUMMARY"
  curl -fsSL "https://sabdab.opig.stats.ox.ac.uk/api/download/all-single-domain-summary" -o "$SUMMARY"
fi
STEPS=${*:-$ALL_STEPS}
echo "using: $PYTHON | $RSCRIPT | $PYMOL"
want() { [[ " $STEPS " == *" $1 "* ]]; }
say() { printf '\n== %s\n' "$*"; }
mkdir -p results

if want fetch; then
  say "fetch: select, download and IMGT-number ($SUMMARY)"
  $PYTHON src/fetch_sabdab_vhh.py --summary "$SUMMARY" --out results \
    --method XRAY --max-resolution 2.5 --nonredundant --validate \
    ${SKIP_DOWNLOAD:+--skip-download}
fi

if want superpose; then
  say "superpose: framework fit + QC"
  $PYTHON src/superpose_vhh.py --vhh-dir results/vhh --out results
fi

if want bsa; then
  say "bsa: pair antigens and compute buried surface area"
  $PYTHON src/cdr_bsa.py --summary "$SUMMARY"
  $PYTHON src/rank_regions.py
fi

if want sequence; then
  say "sequence: UMAP/PCA sequence embedding"
  $PYTHON src/sequence_embedding.py
fi

# colours shared by every R plot (from src/bsa_palettes.py)
BSA_COLORS=$($PYTHON -c 'import sys; sys.path.insert(0,"src"); import bsa_palettes as b; print(",".join(f"{k}={v}" for k,v in b.palette()[1].items()))')
export BSA_COLORS

if want plots; then
  say "plots: ggplot2 panels"
  $RSCRIPT R/plot_cdr_lengths.R
  $RSCRIPT R/plot_sequence_embedding.R
  $RSCRIPT R/plot_bsa_scatter.R
  $RSCRIPT R/plot_cdr3_length_by_region.R
  $RSCRIPT R/plot_bsa_examples.R
fi

if want render; then
  say "render: PyMOL structures and workflow schematic"
  # shellcheck disable=SC2086
  $PYMOL -cq src/render_bsa_examples.py -- $EXAMPLES
  ENSEMBLE=qc $PYMOL -cq src/render_workflow_images.py
  $PYTHON src/make_workflow_panel.py
fi

if want chimerax; then
  if [ -z "$CHIMERAX" ]; then
    say "chimerax: ChimeraX not found, step skipped (everything else is unaffected)"
    echo "   To add the ChimeraX sessions: ./install_chimerax.sh, then ./run_pipeline.sh chimerax figure"
  else
    say "chimerax: sessions with $CHIMERAX"
    mkdir -p results/chimerax/examples
    for v in $EXAMPLES; do   # nanobody + antigen exactly as in the PyMOL renders
      $PYMOL -cq -d "load results/bsa/example_renders/$v.pse; save results/chimerax/examples/${v}_nanobody.pdb, nb; save results/chimerax/examples/${v}_antigen.pdb, ag"
    done
    CXB_DIR=results/chimerax/examples "$CHIMERAX" --nogui --exit chimerax/bsa_examples.py
    CXB_OUT=results/chimerax/bsa_ensemble.cxs "$CHIMERAX" --nogui --exit chimerax/bsa_ensemble.py
    CXB_ID=${DISPLAY_ID:-12pg_C} CXB_OUT=results/chimerax/single_nanobody.cxs "$CHIMERAX" --nogui --exit chimerax/bsa_single.py
  fi
fi

if want figure; then
  say "figure: collecting panels into results/figure/"
  B=results/bsa; F=results/figure
  rm -rf "$F"; mkdir -p "$F"/{a_workflow,b_ensemble,c_cdr_lengths,d_e_umap,f_bsa_scatter,g_cdr3_by_region,h_examples,supplementary/embedding,data}
  cp $B/workflow/workflow_panel_grid.* $B/workflow/workflow_panel_strip.* "$F/a_workflow/" 2>/dev/null || true
  cp results/chimerax/*.cxs "$F/b_ensemble/" 2>/dev/null || true
  cp $B/cdr_length_histograms*.* "$F/c_cdr_lengths/"
  cp $B/embedding/umap_full_by_cdr3_length.* $B/embedding/umap_full_by_hallmark.* "$F/d_e_umap/"
  cp $B/embedding/*.{pdf,png,svg} "$F/supplementary/embedding/"
  cp $B/bsa_top2_ggplot.* "$F/f_bsa_scatter/"
  cp $B/cdr3_length_by_region.* "$F/g_cdr3_by_region/"
  cp $B/bsa_examples_ggplot.* "$F/h_examples/"
  cp $B/example_renders/*.png "$F/h_examples/" 2>/dev/null || true
  cp results/chimerax/examples/*.cxs "$F/h_examples/" 2>/dev/null || true
  cp $B/cdr_bsa.csv $B/region_ranking.csv $B/skipped.tsv results/vhh_table.csv \
     results/superposition_qc.csv results/pipeline_counts.json \
     $B/embedding/sequence_embedding.csv $B/cdr3_length_by_region.csv "$F/data/"
  echo "panels -> $F"
fi

say "done ($STEPS)"
[ -f results/pipeline_counts.json ] && cat results/pipeline_counts.json
