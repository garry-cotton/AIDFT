#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=4000
#SBATCH --time=48:00:00
#SBATCH --partition=gpu
#SBATCH --gres=gpu:quadro_rtx_6000:1

module purge && module load GCC/11.3.0 OpenMPI/4.1.4
source train_nnets/bin/activate
python -u train.nnet.summarizer.py -e wiener -o calibration.1d -t cnn -s small -n 75,75,100 -b 256 -r 0.001,0.0005,0.0001 -d 0.0005,0 -p yes,yes,no --resume --resume_from_best
python -u train.nnet.summarizer.py -e wiener -o calibration.1d -t cnn -s large -n 75,75,100 -b 256 -r 0.001,0.0005,0.0001 -d 0.0005,0 -p yes,yes,no --resume --resume_from_best
