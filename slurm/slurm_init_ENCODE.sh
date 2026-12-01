#!/bin/bash
#!
#! Example SLURM job script for Peta4-CascadeLake (Cascade Lake CPUs, HDR IB)
#! Last updated: Wed 09 Oct BST 2024
#!



#SBATCH -A RYTEN-SL3-CPU

#SBATCH --job-name=init_ENCODE
#SBATCH -p icelake-himem

#SBATCH --output=/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/slurm/%x_%j.out
#SBATCH --error=/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/slurm/%x_%j.err

#SBATCH --time=12:00:00

#SBATCH --cpus-per-task=74

#SBATCH --mem=300GB


# S=/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/slurm
# sbatch -A RYTEN-SL3-CPU --job-name=init_ENCODE_shRNA --cpus-per-task=16 --time=12:00:00 $S/slurm_init_ENCODE.sh shRNA
# squeue -j <new jobid> -o "%i %T %r"


##############################################################
## PIPELINE
##############################################################

module load libiconv/1.17/gcc/rlhw7p3w
module load libiconv/1.16/gcc/aa2kwjch 
module load R/4.3.1-icelake
module load pandoc/2.14.1
module load curl/7.83.0/gcc/ozlrq5hx
module load curl/8.7.1/gcc/d76pzrod
module load gcc/11.3.0/gcc/4zpip55j   

export PATH=/home/sg2173/miniforge3/envs/tesseract_env/bin:$PATH
export TESSDATA_PREFIX=/home/sg2173/miniforge3/envs/tesseract_env/share/tessdata

echo "tesseract: $(which tesseract)"
echo "[$TESSDATA_PREFIX]"

export ENCODE_ANALYSIS_TYPE=${1:?Usage: sbatch --job-name=init_ENCODE_<type> slurm_init_ENCODE.sh <CRISPR|shRNA>}
echo "starting ($ENCODE_ANALYSIS_TYPE)..."
cd /rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/recount3-database-project
Rscript -e '.libPaths("/rds/user/sg2173/hpc-work/moved_from_home_dir/R/x86_64-pc-linux-gnu-library/4.3")'
Rscript -e 'source("/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/recount3-database-project/init_ENCODE.R")'
echo "done!"
