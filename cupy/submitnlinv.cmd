#!/bin/bash
#SBATCH --qos=regular
#SBATCH --time=12:00:00
#SBATCH --constraint=gpu
#SBATCH --gpus=1
#SBATCH -A m2116
#SBATCH --output=%x.out%j
#SBATCH --mail-type=begin,end,fail
#SBATCH --mail-user=erik.hansen@wisc.edu

module load intel
module load forge
module load python
module list
python3 -m pip list

srun -n 1 python3 startnlinvtest.py "$1" "$2" "$3"
