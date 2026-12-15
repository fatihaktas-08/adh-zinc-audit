#!/bin/bash
#SBATCH -J ide44_fprime
#SBATCH -p debug
#SBATCH -N 1
#SBATCH -n 6
#SBATCH -c 1
#SBATCH --time=01:00:00
#SBATCH -o /arf/scratch/faktas/IDE44_H51Q_fprime/slurm_%j.out
#SBATCH -e /arf/scratch/faktas/IDE44_H51Q_fprime/slurm_%j.err

set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

SERVALCAT=/arf/scratch/faktas/envs/servalcat_ide44/bin/servalcat
INDIR=/arf/scratch/faktas/IDE44_H51Q_fprime/inputs
MONLIB=/arf/scratch/faktas/IDE44_H51Q_fprime/monomers
RUNDIR=/arf/scratch/faktas/IDE44_H51Q_fprime/runs
cd "$RUNDIR"

echo "Start: $(date)"

run_one() {
    local pdb=$1
    local mtz=$2
    local cond=$3
    shift 3
    local out="${pdb}_${cond}"
    echo "Launching $out"
    "$SERVALCAT" refine_xtal_norefmac \
        --hklin "$INDIR/$mtz" \
        --labin FP,SIGFP,FREE \
        --free 0 \
        --model "$INDIR/${pdb}.cif" \
        --monlib "$MONLIB" \
        -s xray \
        --ncycle 10 \
        --adp aniso \
        "$@" \
        -o "$out" \
        > "${out}.log" 2>&1
    echo "Finished $out (exit $?)"
}

# Condition (a): no f_prime
run_one 8G41 8g41_final.mtz a_nofprime &
run_one 8G39 8g39_final.mtz a_nofprime &

# Condition (b): Cu K-alpha wavelength 1.5418 A (Zn f_prime=-1.542, f_dprime=0.679)
run_one 8G41 8g41_final.mtz b_fprime --wavelength 1.5418 &
run_one 8G39 8g39_final.mtz b_fprime --wavelength 1.5418 &

# Condition (c): (b) + catalytic Zn (A401, B401) occupancy free
run_one 8G41 8g41_final.mtz c_fprime_occ --wavelength 1.5418 --keyword_file "$INDIR/occ_cat_zn.txt" &
run_one 8G39 8g39_final.mtz c_fprime_occ --wavelength 1.5418 --keyword_file "$INDIR/occ_cat_zn.txt" &

wait
echo "All done: $(date)"
