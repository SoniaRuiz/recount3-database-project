#!/bin/bash
#!
#! SLURM array job — load the 19 chunks still missing, each cut into 3 parts of 20M rows,
#! so every task fits inside a 12 h limit. 19 chunks x 3 parts = tasks 0-56.
#! Writes chunk_NNN_pP.sqlite into chunk_dbs/.
#!

#SBATCH -J isopedia_chunk_db
#SBATCH -t 12:00:00
#SBATCH -p icelake-himem
#SBATCH --mem=32G
#SBATCH --array=0-56%12
#SBATCH --output=/home/sg2173/PROJECTS/lrRNAseq/isopedia_test/slurm/chunk_db_%A_%a.out
#SBATCH --error=/home/sg2173/PROJECTS/lrRNAseq/isopedia_test/slurm/chunk_db_%A_%a.err

module load R/4.3.1-icelake
module load gcc/11

CH=/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/introverse_v2/database
SCRIPT=/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/isopedia_loading/34_database_isopedia_chunks.R

# Chunks still to load (the other nine are already finished as whole-chunk databases)
CHUNKS=(1 5 6 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27)
PARTS=3
ROWS_PER_PART=20000000

CHUNK=${CHUNKS[$((SLURM_ARRAY_TASK_ID / PARTS))]}
PART=$((SLURM_ARRAY_TASK_ID % PARTS))
FIRST=$((PART * ROWS_PER_PART + 1))
LAST=$(((PART + 1) * ROWS_PER_PART))

CHUNK_ID=$(printf "%03d" "$CHUNK")
IN_FILE=$CH/bed/chunks/chunk_${CHUNK_ID}.f1.tsv.gz
DB_DIR=$CH/chunk_dbs
DB_FILE=$DB_DIR/chunk_${CHUNK_ID}_p${PART}.sqlite

mkdir -p "$DB_DIR"
if [ ! -f "$IN_FILE" ]; then echo "MISSING: $IN_FILE"; exit 1; fi

echo "chunk $CHUNK part $PART: rows $FIRST-$LAST"
echo "START: $(date)"
time Rscript "$SCRIPT" "$IN_FILE" "$DB_FILE" "$FIRST" "$LAST"
STATUS=$?
echo "END: $(date)"
echo "EXIT_STATUS: $STATUS"
ls -la "$DB_FILE"
exit $STATUS
