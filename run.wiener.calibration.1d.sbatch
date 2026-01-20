#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem-per-cpu=4000
#SBATCH --time=48:00:00
#SBATCH --partition=compute
#SBATCH --output="wiener.calibration.1d.out"

module purge && module load GCC/11.3.0 OpenMPI/4.1.4 RStudio/2022.07.2+576-Java-11.0.18-R-4.2.1
Rscript --vanilla simulations/main.R -e wiener -o calibration.1d --nsim 1100000 --ncore 32
