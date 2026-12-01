#!/bin/bash
#!
#! Example SLURM job script for Peta4-CascadeLake (Cascade Lake CPUs, HDR IB)
#! Last updated: Wed 09 Oct BST 2024
#!

#SBATCH -A RYTEN-SL2-CPU

#SBATCH -J init_TCGA
#SBATCH -t 24:00:00 
#SBATCH -p icelake-himem
#SBATCH --mem=200GB
#SBATCH --output=/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/slurm/init_TCGA_%j.out
#SBATCH --error=/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/slurm/init_TCGA_%j.err

##############################################################
## PIPELINE
##############################################################


# S=/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/slurm
# sbatch -A RYTEN-SL3-CPU -J init_GTEx --time=12:00:00 --output=$S/init_GTEx_%j.out --error=$S/init_GTEx_%j.err $S/slurm_init.sh
# squeue -u sg2173 -o "%i %j %a %T %r"

module load libiconv/1.17/gcc/rlhw7p3w
module load libiconv/1.16/gcc/aa2kwjch 
module load R/4.3.1-icelake
module load pandoc/2.14.1
module load curl/7.83.0/gcc/ozlrq5hx
module load curl/8.7.1/gcc/d76pzrod

echo "starting..."
Rscript -e 'source("/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/init.R")'
echo "done!"