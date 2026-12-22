# Running on Bunya

Read RCC's Bunya documentation first, in particular the rules for login nodes, QoS and storage (https://docs.hpc.rcc.uq.edu.au), and the rules for AI agents if one works there for you (https://docs.hpc.rcc.uq.edu.au/guides/ai-llm-agents/agents/).

## How a run works

Nextflow must not run on a login node, and Apptainer is not installed there: it exists only on compute nodes (batch and interactive jobs).
So a run is a small Slurm **head job** that runs Nextflow, and the `bunya` profile submits every task as its own Slurm job, sized by its process label.
[`assets/bunya/run_gmaio.slurm`](../assets/bunya/run_gmaio.slurm) is a template: edit its paths and parameters, then `sbatch` it.
Give the head job a walltime longer than the whole run; with the work directory on scratch, resubmitting it resumes (`-resume`).

Building `.sif` images (for example `containers/dorado_2.2.0.def`), pulling images and downloading databases (`--mode download_dbs`) also run inside a job.
Compute nodes have outbound internet.

## Profiles and parameters

| Profile | What it does |
|---|---|
| `bunya` | SLURM executor on the `general` partition; account and QoS from `--slurm_account` (default `a_ace`) and `--slurm_qos` (default `normal`) |
| `bunya_gpu` | `bunya` plus GPU jobs for the `gpu`-labelled processes (dorado basecalling and polishing) on `gpu_cuda` with `--slurm_gpu_qos` (default `gpu`) |

Bunya rejects jobs without an account, partition and QoS, so every job carries all three.
Keep `--slurm_qos normal`: `debug` and `short` allow only two running jobs per user.

`--bunya_gpu_options` sets the GPU request.
The default, `--gres=gpu:1 --constraint=cuda40gb --batch=cuda40gb`, takes a 40 GB slice of an A100 or H100, which is plenty for dorado and starts much sooner.
Whole H100s (`--bunya_gpu_options '--gres=gpu:h100:1'`) are the most contended GPUs on Bunya: in a test on 2026-12-21, Slurm estimated a week's wait for one, while a 40 GB-class job started within 20 minutes.

The profile submits at most 30 jobs a minute, keeps at most 100 queued, checks the queue once a minute, and retries `sbatch` when the Slurm controller is briefly unreachable.

## Storage

| Location | Limit | Use |
|---|---|---|
| `/home/$USER` | 50 GB | not for data, runs or caches |
| `/scratch/user/$USER` | 300 GB (5 TB for at most 2 weeks) | small runs, the pipeline checkout, image caches |
| `/scratch/project/<name>` | per project | large runs and shared databases |
| `$TMPDIR` | `/scratch/temp/<jobid>`: shared scratch, per job, deleted at job end | each task's working files (automatic) |

The `bunya` profile sets `--task_scratch true`: each task runs in its job's `$TMPDIR` (a private folder on shared scratch that Slurm creates for every job and deletes at its end) and copies back only its declared outputs to the work directory.
Tools' temporary files therefore stay out of the work directory and its project's file and space quotas.
It is not local disk, so they still load the shared filesystem (checked 2026-12-22; a node's own disk is `/tmp`).
`--task_scratch false` runs each task directly in its work directory instead, which keeps everything a task wrote (useful for debugging); `--task_scratch <path>` gives each task a temporary folder inside that path.
The work directory itself must be on shared scratch, because task jobs run on other nodes than the head job.
A metagenome run's work directory easily outgrows `/scratch/user`'s 300 GB: put `-w` and `--outdir` on a scratch project with room, and delete `work/` once the results are checked.
Scratch files not accessed for 90 days are deleted automatically.

Set `NXF_HOME`, `NXF_APPTAINER_CACHEDIR` and `APPTAINER_CACHEDIR` to scratch (the template does), and `APPTAINER_TMPDIR` to `$TMPDIR`.
Apptainer binds `/home` and `/scratch/user` automatically; for `/scratch/project/<name>` your job must run with that project's group.

## Databases

`conf/local.config`'s `/srv/db` paths do not exist on Bunya: pass Bunya paths on the command line (as the template does) or in a small config given with `-c`.
See [databases.md](databases.md) for each parameter, and `--mode download_dbs` to fetch them.

## Dorado on Bunya

Use `-profile bunya_gpu`.
Download the dorado models once into a folder on scratch and pass `--dorado_models_dir` ([containers.md](containers.md#dorado-models)), so tasks neither download per sample nor depend on the network.
The dorado image needs a CUDA driver of at least 525.105; Bunya's GPU nodes meet it (driver 615 on the H100 nodes, 2026-12-21).
Tested on Bunya: basecalling, demultiplexing and polishing of dorado's own test data with dorado 2.2.0, models read from `--dorado_models_dir`.

## Nextflow version

The pipeline needs Nextflow 26.10 or later; Bunya's `nextflow` modules are older (25.04.6 at most, 2026-12-21).
The template therefore downloads the official Nextflow launcher once into `~/bin/nextflow` and pins the version with `NXF_VER=26.10.8`; the launcher fetches that release on first use, inside the job (compute nodes have internet), and Bunya's Java 17 runs it.
