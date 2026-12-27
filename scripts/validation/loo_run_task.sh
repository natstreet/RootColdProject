#!/bin/bash
#SBATCH -A PROJECT
#SBATCH -J complex_loo
#SBATCH -o logs/task_%a.out
#SBATCH -e logs/task_%a.out
ulimit -c 0
W=${LOO_WORK_DIR:?set LOO_WORK_DIR to the working folder of the leave-one-sample-out runs}
cd $W
export PIXI_HOME=$W/.pixi_home PIXI_CACHE_DIR=$W/.pixi_cache
D=$(mktemp -d $W/runs/t${SLURM_ARRAY_TASK_ID}_XXXX)
cd $D && $W/pixi run --manifest-path $W/pixi.toml Rscript $W/loo_task.R $W $SLURM_ARRAY_TASK_ID
rc=$?
cd $W && rm -rf $D
exit $rc
