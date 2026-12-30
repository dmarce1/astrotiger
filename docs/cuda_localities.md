# Launch OctoII on HPX localities

Run `python3 launch_octoii.py [launcher options] -- path/to/octoII [application options]`.
This is an opt-in launcher. Existing direct runs, explicit CPU validation
layouts and benchmark launchers are unchanged. Use Python 3.9 or newer and
an HPX build with networking for more than one locality.

On each node the launcher uses one locality per allocated, visible GPU.
A CPU node gets one locality. The total passed to HPX is the sum over
nodes. For example, on two nodes with two GPUs each, HPX starts four
localities. The second task on *each* node uses its own second device.
After binding, every GPU worker sees just one CUDA device, ordinal zero.
The launcher sets the mask before the application starts, so it covers
every HPX worker thread. HPX handles all inter-locality communication.

## One host

Use only devices assigned to your job. For example, if the assigned
`CUDA_VISIBLE_DEVICES` is `3,1`, the first locality gets `3` and the second
gets `1`. The launcher keeps the supplied order. It never inventories
system GPUs. Use a list of ordinals, a list of unambiguous GPU UUIDs, or
a single MIG identifier. Mixed identity formats and duplicate or overlapping
entries are rejected. CUDA stops at `-1`.

```sh
# Run inside the assigned CPU and GPU masks.
OCTOII_CUDA=1 python3 launch_octoii.py --threads 2 -- ./build/octoII \
    --run.problem=sod_3d --amr.levels=1 --amr.parallel=true --amr.distributed=true
```

Local multi-GPU launches use the HPX TCP parcelport on one host. Workers
inherit the CPU mask and use `--hpx:bind=none`. For independent CPU masks
per locality use the Slurm path. Supply `--threads` before the command
(default 1 per locality). Leave HPX node selection to the launcher. Existing
driver prefixes can pass matching thread and locality counts. Mismatches
fail before starting OctoII. Select a distributed problem and its distribution options
when you want work on other localities.

| Backend selection | Behavior |
| --- | --- |
| `OCTOII_CUDA=0`, empty or unset | One CPU locality per node, even if GPUs are visible. |
| `OCTOII_CUDA=auto` | One locality per visible GPU. With no assignment, one CPU locality. Solver thresholds still apply. |
| `OCTOII_CUDA=1` | Require GPU assignment. Fail if the local mask is missing or empty. |
| `--bind-only` | Require GPU assignment but keep the backend variable unchanged for independent controls such as `--mcfld.cuda=true`. |

## Slurm

Inside an allocation, specify the number of allocated GPUs **per node** for
a uniform step. In this example each node has two GPUs and at least four
CPUs. Use `--slurm a100:2` for a typed A100 allocation or `--slurm auto`
to take the count and optional type from `SLURM_GPUS_PER_NODE`. If the
scheduler does not set this variable, pass the allocation explicitly.
The launcher asks `srun` for two tasks per node and one GPU per task.
Slurm sets the actual masks on the compute nodes. The batch node's device
IDs are never copied into task command lines.

```sh
OCTOII_CUDA=1 python3 launch_octoii.py --slurm 2 --threads 2 -- ./build/octoII \
    --run.problem=sod_3d --amr.levels=1 --amr.parallel=true --amr.distributed=true
OCTOII_CUDA=0 python3 launch_octoii.py --slurm 0 -- ./build/octoII --run.listProblems
```

Use a site-supported HPX parcelport and a Python, launcher and executable
available at the same paths on all nodes. The `--slurm` option starts a
step across `SLURM_JOB_NUM_NODES`. Sites without `--gpus-per-task` or with
an existing step can launch the task wrapper directly. For example, for
one node allocated two GPUs and a shared two-device mask per task:

```sh
OCTOII_CUDA=1 srun -N1 -n2 --ntasks-per-node=2 --gpu-bind=none --kill-on-bad-exit=1 \
    python3 launch_octoii.py --task -- ./build/octoII \
    --run.problem=sod_3d --amr.levels=1 --amr.parallel=true --amr.distributed=true
```

`--task` selects by `SLURM_LOCALID` from each node's shared mask.
`SLURM_STEP_NUM_TASKS` and `SLURM_STEP_TASKS_PER_NODE` take precedence over
allocation counts. Use a single step with a matching layout for nodes with
different allocations, for example `2,1` with two GPUs and a CPU node in
`auto` mode. This describes placement only. Check that the chosen solver
supports that combination.

If Slurm already provides one device per task, keep that device even for
a nonzero local index. The wrapper recognizes `SLURM_GPUS_PER_TASK=1` and typed equivalents.
Use `--bound-task` explicitly only if the scheduler guarantees distinct
assignments and does not advertise that variable. Device cgroups may show
`0` in every process. Only the scheduler can guarantee physical uniqueness
across such masks. A shared singleton is insufficient for multiple tasks.

Run `python3 -B tests/test_cuda_localities.py` to check placement without
Slurm, HPX or CUDA. The tests use synthetic masks and a Python process
in place of OctoII. For hardware validation compare a direct one-device
run and a launched run with the same solver inputs, CPU placement, GPU,
thread count and build.

For a two-GPU validation on one host with both GPUs assigned, the existing
species driver can use the launcher directly. Use an absolute script path
because the driver changes working directories.

```sh
python3 benchmark/check_species_hpx.py ./build/octoII --cuda --localities 2 \
    --launcher "python3 $PWD/launch_octoii.py"
```

## References

* [Diehl et al., p. 5](https://www.nic.uoregon.edu/~khuck/papers/ross2022.pdf#page=5)
  used one HPX locality per GPU on Piz Daint and Summit.
* [HPX batch systems](https://docs.hpx.dev/latest/html/manual/running_on_batch_systems.html)
  describes launching multiple localities with Slurm.
* [Slurm GRES](https://slurm.schedmd.com/gres.html) and
  [srun](https://slurm.schedmd.com/srun.html) document step masks and task placement.
* [CUDA device enumeration](https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/environment-variables.html)
  explains mask ordering, UUIDs and visible ordinals.
