#!/bin/bash
#!
#! TEST — load a small chunk_test file into a throwaway SQLite database
#! Usage: sbatch test_database_load.slurm                              (20k rows)
#!        sbatch --export=ALL,TEST_IN=chunk_test100k.f1.tsv.gz test_database_load.slurm
#!        add FIRST_ROW=1,LAST_ROW=50000 and TEST_DB=<path> to load only part of the file
#!

#SBATCH -J isopedia_db_test
#SBATCH -t 01:00:00
#SBATCH -p icelake-himem
#SBATCH --mem=16G
#SBATCH --output=/home/sg2173/PROJECTS/lrRNAseq/isopedia_test/slurm/db_test_%j.out
#SBATCH --error=/home/sg2173/PROJECTS/lrRNAseq/isopedia_test/slurm/db_test_%j.err

module load R/4.3.1-icelake
module load gcc/11

CH=/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/introverse_v2/database
SCRIPT=/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/isopedia_loading/34_database_isopedia_chunks.R
TEST_IN=${TEST_IN:-chunk_test.f1.tsv.gz}
DB=${TEST_DB:-$CH/isopedia_test.sqlite}

rm -f "$DB"
echo "input: $TEST_IN | rows: ${FIRST_ROW:-1}-${LAST_ROW:-end} | db: $DB"
echo "START: $(date)"
time Rscript "$SCRIPT" "$CH/bed/chunks/$TEST_IN" "$DB" $FIRST_ROW $LAST_ROW
STATUS=$?
echo "END: $(date)"
echo "EXIT_STATUS: $STATUS"
ls -la "$DB"
exit $STATUS
