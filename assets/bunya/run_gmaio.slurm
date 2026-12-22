#!/bin/bash --login
# gmaio head job on Bunya: runs Nextflow, which submits every task as its own Slurm job.
# Edit the paths below, then: sbatch run_gmaio.slurm   (see docs/bunya.md)
# Bunya agent rules: https://docs.hpc.rcc.uq.edu.au/guides/ai-llm-agents/agents/
#SBATCH --job-name=gmaio_head
#SBATCH --account=a_ace
#SBATCH --partition=general
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00
#SBATCH -o slurm-%j.output
#SBATCH -e slurm-%j.error
set -euo pipefail

REPO=/scratch/user/$USER/gmaio          # pipeline checkout (with containers/*.sif)
RUN=/scratch/user/$USER/gmaio_runs/run1 # work + results; any scratch fileset with room
DB=/scratch/user/$USER/databases        # reference databases

# Nextflow 26.10 via the official launcher (the site module is older): fetched once, then pinned.
export NXF_VER=26.10.8
NF=$HOME/bin/nextflow
if [[ ! -x $NF ]]; then
    mkdir -p $HOME/bin
    curl -fsSL -o $NF https://github.com/nextflow-io/nextflow/releases/download/v$NXF_VER/nextflow
    chmod +x $NF
fi
# Nextflow state and image caches on scratch: /home is 50 GB.
export NXF_HOME=$REPO/.nextflow NXF_APPTAINER_CACHEDIR=$REPO/.apptainer_cache \
       APPTAINER_CACHEDIR=$REPO/.apptainer_cache APPTAINER_TMPDIR=$TMPDIR NXF_OPTS="-Xms512m -Xmx3g"
mkdir -p $RUN && cd $RUN

# The work dir must be on shared scratch (task jobs run on other nodes); each task itself
# runs in its job's $TMPDIR (--task_scratch true, the bunya default) and copies back only its outputs.
$NF run $REPO -profile bunya -ansi-log false -resume \
    --mode illumina_metagenome --input $RUN/samplesheet.csv \
    --outdir $RUN/results -w $RUN/work \
    --host_ref $DB/host/host.fa.gz \
    --gtdbtk_db $DB/gtdbtk/release232 \
    --checkm2_db $DB/checkm2/uniref100.KO.1.dmnd \
    --checkm1_db $DB/checkm1 \
    --eggnog_db $DB/eggnog/5.0 \
    --genomad_db $DB/genomad/genomad_db_v1.9 \
    --checkv_db $DB/checkv/checkv-db-v1.5 \
    --singlem_metapackage $DB/singlem/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb \
    --sylph_db $DB/sylph/gtdb-r232-c200-dbv2.syl2db \
    --sylph_tax_metadata $DB/sylph/gtdb_r232_metadata.tsv.gz \
    --dram_db $DB/DRAM_1.4.6
# Nanopore with POD5 basecalling or dorado polishing: use -profile bunya_gpu and add
#   --dorado_models_dir $DB/dorado_models
