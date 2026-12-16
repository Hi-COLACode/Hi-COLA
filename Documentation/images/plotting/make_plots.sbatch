#!/usr/bin/env bash
#SBATCH --job-name=hicola-doc-plots
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/users/garethcd/other_projects/hicola/hicola-doc-plots/%x-%j.log
#SBATCH --partition=sciama4.q
##SBATCH --account=<account>

set -euo pipefail

# Use the environment created for the plotting tools
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /mnt/lustre2/shared_conda/envs/garethcd/hicola-plots
export MPLBACKEND=Agg

SIMS=/mnt/lustre2/HI-COLA/knaidoo/Lightcones/V2/sims
FE=/mnt/lustre2/HI-COLA/knaidoo/Lightcones/V2/inputs/HiCOLA_frontend
OUT=/users/garethcd/other_projects/hicola/hicola-doc-plots/outputs
LCDM=$SIMS/LCDM_LIGHT_B512_N512_M1536_R1
# Simulation names in the output file names: RUN is "" or "new_"
RUN=""
LCDM_NAME=LCDM
# Redshifts for the boost figures, where the galileon effect appears (z <~ 2)
REDSHIFTS="0 0.5 1 2"
# Wide range for the single-run figure, from the initial conditions to today
HISTORY_REDSHIFTS="0 1 2.918 6.245 15.696 47"
REF_LABEL='$\Lambda$CDM'
# The cubic Galileon frontend tables start at a = 1e-3; earlier values are held constant
A_MIN=1e-3
# Late times only, where the f_phi runs differ from LCDM (a = 0.1 is z = 9)
A_LATE=0.1
FPHI="0p2 0p4 0p6 0p8 1p0"

# Each run's files; P(k) and growth wildcards stay quoted so the tools expand them
sim() { echo "$SIMS/cuGal_f$1_LIGHT_B512_N512_M1536_R1"; }
fe_pair() { echo "$FE/cuGal_f$1_Planck_expansion.txt:$FE/cuGal_f$1_Planck_force.txt"; }
label() { echo "\$f_\\phi = ${1/p/.}\$"; }

REF_FE=$(fe_pair 0p0)
REF_BACKGROUND="$LCDM/cosmology_${LCDM_NAME}.txt"
REF_GROWTH="$LCDM/gravitymodel_${LCDM_NAME}_k*.txt"
REF_POFK="$LCDM/pofk_${LCDM_NAME}_cb_z*.txt"

# Single runs without a reference
hicola_plot_pofk \
    "$REF_POFK" \
    --redshifts $REDSHIFTS \
    --label "$REF_LABEL" \
    --out $OUT/pofk-lcdm.png

hicola_plot_pofk \
    "$REF_POFK" \
    --redshifts $HISTORY_REDSHIFTS \
    --label "$REF_LABEL" \
    --out $OUT/pofk-lcdm-history.png

hicola_plot_background \
    "$REF_BACKGROUND" \
    --label "$REF_LABEL" \
    --a-range $A_MIN \
    --out $OUT/background-lcdm.png

hicola_plot_frontend \
    "$(fe_pair 1p0)" \
    --label "$(label 1p0)" \
    --a-range $A_MIN \
    --out $OUT/frontend-f1p0-alone.png

hicola_plot_growth \
    "$(sim 1p0)/gravitymodel_${RUN}cuGal_f1p0_k*.txt" \
    --label "$(label 1p0)" \
    --a-range $A_MIN \
    --out $OUT/growth-f1p0-alone.png

# Every f_phi in one figure per tool, smallest f_phi first
fe_all=(); background_all=(); growth_all=(); pofk_all=(); labels=()
for f in $FPHI
do
    fe_all+=("$(fe_pair $f)")
    background_all+=("$(sim $f)/cosmology_${RUN}cuGal_f${f}.txt")
    growth_all+=("$(sim $f)/gravitymodel_${RUN}cuGal_f${f}_k*.txt")
    pofk_all+=("$(sim $f)/pofk_${RUN}cuGal_f${f}_cb_z*.txt")
    labels+=("$(label $f)")
done

hicola_plot_frontend \
    "${fe_all[@]}" \
    --label "${labels[@]}" \
    --reference "$REF_FE" \
    --reference-label "$REF_LABEL" \
    --a-range $A_MIN \
    --bands 0.05 0.1 \
    --out $OUT/frontend-all.png

hicola_plot_background \
    "${background_all[@]}" \
    --label "${labels[@]}" \
    --reference "$REF_BACKGROUND" \
    --reference-label "$REF_LABEL" \
    --a-range $A_MIN \
    --bands 0.05 0.1 \
    --out $OUT/background-all.png

# The same background figure from a = 0.1 to today
hicola_plot_background \
    "${background_all[@]}" \
    --label "${labels[@]}" \
    --reference "$REF_BACKGROUND" \
    --reference-label "$REF_LABEL" \
    --a-range $A_LATE \
    --bands 0.05 0.1 \
    --out $OUT/background-all-late.png

hicola_plot_growth \
    "${growth_all[@]}" \
    --label "${labels[@]}" \
    --reference "$REF_GROWTH" \
    --reference-label "$REF_LABEL" \
    --a-range $A_MIN \
    --bands 0.05 0.1 \
    --out $OUT/growth-all.png

hicola_plot_pofk \
    "${pofk_all[@]}" \
    --label "${labels[@]}" \
    --reference "$REF_POFK" \
    --reference-label "$REF_LABEL" \
    --redshifts $REDSHIFTS \
    --bands 0.05 0.1 \
    --out $OUT/pofk-all.png

# One figure per f_phi and tool, each against LCDM
for f in $FPHI
do
    hicola_plot_frontend \
        "$(fe_pair $f)" \
        --label "$(label $f)" \
        --reference "$REF_FE" \
        --reference-label "$REF_LABEL" \
        --a-range $A_MIN \
        --out $OUT/frontend-f$f.png

    hicola_plot_background \
        "$(sim $f)/cosmology_${RUN}cuGal_f${f}.txt" \
        --label "$(label $f)" \
        --reference "$REF_BACKGROUND" \
        --reference-label "$REF_LABEL" \
        --a-range $A_MIN \
        --out $OUT/background-f$f.png

    hicola_plot_growth \
        "$(sim $f)/gravitymodel_${RUN}cuGal_f${f}_k*.txt" \
        --label "$(label $f)" \
        --reference "$REF_GROWTH" \
        --reference-label "$REF_LABEL" \
        --a-range $A_MIN \
        --out $OUT/growth-f$f.png

    hicola_plot_pofk \
        "$(sim $f)/pofk_${RUN}cuGal_f${f}_cb_z*.txt" \
        --label "$(label $f)" \
        --reference "$REF_POFK" \
        --reference-label "$REF_LABEL" \
        --redshifts $REDSHIFTS \
        --out $OUT/pofk-f$f.png
done