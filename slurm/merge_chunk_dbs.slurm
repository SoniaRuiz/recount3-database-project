#!/bin/bash
#!
#! Merge per-chunk SQLite databases into one. Resumable: the final database records which
#! sources are already merged, so this job can be submitted again, or chained.
#!
#! Environment variables (pass with --export=ALL,NAME=value,...):
#!   FINAL_DB       final database (default: a test file, so nothing real is touched by accident)
#!   DELETE_AFTER   TRUE = delete each source database once merged (default FALSE)
#!   CREATE_INDEX   TRUE = in the LAST stage only, build the junctionID index (default FALSE)
#!   MAX_HOURS      stop starting new sources after this many hours (default 8)
#!   MERGE_FILES    space-separated source databases (default: all chunk_*.sqlite in chunk_dbs/)
#!
#! A chain of stages, each starting when the previous one has finished:
#!   J=$(sbatch --parsable --export=ALL,FINAL_DB=<db>,DELETE_AFTER=TRUE merge_chunk_dbs.slurm)
#!   J=$(sbatch --parsable --dependency=afterok:$J --export=ALL,FINAL_DB=<db>,DELETE_AFTER=TRUE merge_chunk_dbs.slurm)
#!   ... (repeat) ...
#!   sbatch --dependency=afterok:$J --export=ALL,FINAL_DB=<db>,DELETE_AFTER=TRUE,CREATE_INDEX=TRUE merge_chunk_dbs.slurm
#!

#SBATCH -J isopedia_merge
#SBATCH -t 12:00:00
#SBATCH -p icelake-himem
#SBATCH --mem=32G
#SBATCH --output=/home/sg2173/PROJECTS/lrRNAseq/isopedia_test/slurm/merge_%j.out
#SBATCH --error=/home/sg2173/PROJECTS/lrRNAseq/isopedia_test/slurm/merge_%j.err

module load R/4.3.1-icelake
module load gcc/11

CH=/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/introverse_v2/database
SCRIPT=/home/sg2173/PROJECTS/srRNAseq/recount3-database-project/isopedia_loading/34_merge_chunk_dbs.R

FINAL_DB=${FINAL_DB:-$CH/isopedia_merge_test.sqlite}
DELETE_AFTER=${DELETE_AFTER:-FALSE}
CREATE_INDEX=${CREATE_INDEX:-FALSE}
MAX_HOURS=${MAX_HOURS:-8}

# SQLite sorts large indexes in temporary files; keep them on /rds, not on the small node-local /tmp
export SQLITE_TMPDIR=$CH/sqlite_tmp
mkdir -p "$SQLITE_TMPDIR"

echo "final db: $FINAL_DB | delete_after: $DELETE_AFTER | create_index: $CREATE_INDEX | max_hours: $MAX_HOURS"
echo "files: ${MERGE_FILES:-<all chunk databases in chunk_dbs>}"
echo "START: $(date)"
time Rscript "$SCRIPT" "$FINAL_DB" "$DELETE_AFTER" "$CREATE_INDEX" "$MAX_HOURS" $MERGE_FILES
STATUS=$?
echo "END: $(date)"
echo "EXIT_STATUS: $STATUS"
ls -la "$FINAL_DB"
exit $STATUS
