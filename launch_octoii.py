#!/usr/bin/env python3
"""Launch OctoII with one HPX locality per allocated GPU, or one CPU locality per node."""

import argparse
import os
from pathlib import Path
import re
import signal
import subprocess
import sys


def number(value, name, minimum=0):
    if not re.fullmatch(r"[0-9]+", value) or int(value) < minimum:
        raise ValueError(f"invalid {name}: {value!r}")
    return int(value)


def devices(env, required):
    # Never derive a physical ordinal from a job-wide list or query unassigned GPUs.
    mask = env.get("CUDA_VISIBLE_DEVICES", "")
    ids = []
    for token in mask.split(",") if mask else ():
        if token == "-1":  # CUDA stops enumerating here. Never expose a later token.
            break
        if not re.fullmatch(r"0|[1-9][0-9]*|GPU-[0-9A-Fa-f]+(?:-[0-9A-Fa-f]+)*"
                            r"|MIG-(?:GPU-)?[0-9A-Fa-f]+(?:-[0-9A-Fa-f]+)*(?:/[0-9]+/[0-9]+)?", token):
            raise ValueError(f"invalid CUDA_VISIBLE_DEVICES entry {token!r}")
        ids.append(token)
    if required and not ids:
        raise ValueError("GPU requested without an assigned CUDA_VISIBLE_DEVICES mask")
    if len(ids) > 1:
        if all(token.isdigit() for token in ids):
            if len(set(ids)) != len(ids):
                raise ValueError("duplicate GPU ordinal")
        elif all(token.startswith("GPU-") for token in ids):
            ordered = sorted(token.lower() for token in ids)
            if any(b.startswith(a) for a, b in zip(ordered, ordered[1:])):
                raise ValueError("overlapping GPU UUIDs")
        else:
            raise ValueError("use only ordinals, only GPU UUIDs, or one MIG device")
    return ids


def placement(env):
    """Read the *step* layout, including compressed lists such as 2(x3),1."""
    local = number(env["SLURM_LOCALID"], "SLURM_LOCALID")
    total = number(env.get("SLURM_STEP_NUM_TASKS") or env.get("SLURM_NTASKS", ""), "task count", 1)
    layout = env.get("SLURM_STEP_TASKS_PER_NODE") or env.get("SLURM_TASKS_PER_NODE")
    if layout:
        node = number(env["SLURM_NODEID"], "SLURM_NODEID")
        count = None
        size = 0
        for part in layout.split(","):
            field = re.fullmatch(r"([1-9][0-9]*)(?:\(x([1-9][0-9]*)\))?", part)
            if not field:
                raise ValueError(f"invalid Slurm task layout {layout!r}")
            tasks, copies = map(int, field.groups("1"))
            if 0 <= node < copies:
                count = tasks
            node -= copies
            size += tasks * copies
        if count is None or size != total:
            raise ValueError("inconsistent Slurm step layout")
    else:
        count = number(env.get("SLURM_NTASKS_PER_NODE", ""), "tasks per node", 1)
        if count * number(env.get("SLURM_STEP_NUM_NODES", "1"), "step nodes", 1) != total:
            raise ValueError("expected a uniform Slurm step")
    if local >= count:
        raise ValueError("SLURM_LOCALID exceeds task count on this node")
    return local, count, total


def bind(env, ids, index, count, bound=False):
    # A scheduler singleton may be ordinal 0 for *every* task under device cgroups.
    if bound and len(ids) == 1:
        device = ids[0]
    elif count == max(1, len(ids)):
        device = ids[index] if ids else ""
    else:
        raise ValueError(f"{count} tasks on node but {len(ids)} assigned GPUs; "
                         "use one task per GPU, or one for CPU")
    child = env.copy()
    child["CUDA_VISIBLE_DEVICES"] = device
    if not device:
        child["OCTOII_CUDA"] = "0"
    return child


def local_group(command, env, ids):
    # Only this single-host TCP path uses the HPX node number as a local index.
    children = {}

    def stop(signum, frame):
        raise SystemExit(128 + signum)

    previous = signal.signal(signal.SIGTERM, stop)
    try:
        for index in range(len(ids)):
            child = subprocess.Popen([*command, f"--hpx:node={index}"],
                                     env=bind(env, ids, index, len(ids)))
            children[child.pid] = child
        while children:
            pid, result = os.wait()
            child = children.pop(pid)
            child.returncode = os.waitstatus_to_exitcode(result)
            if child.returncode:
                return child.returncode if child.returncode > 0 else 128 - child.returncode
        return 0
    finally:
        signal.signal(signal.SIGTERM, previous)
        for child in children.values():
            child.terminate()
        for child in children.values():
            try:
                child.wait(timeout=2)
            except subprocess.TimeoutExpired:
                child.kill()
                child.wait()


def gpu_request(spec, env, gpu, required):
    # Slurm requires a typed step for a typed job allocation.
    if spec == "auto":
        spec = env.get("SLURM_GPUS_PER_NODE", "") if gpu else "0"
    match = re.fullmatch(r"([A-Za-z0-9_.-]+:)?([0-9]+)", spec)
    if not match:
        raise ValueError("specify --slurm [TYPE:]COUNT or set SLURM_GPUS_PER_NODE for auto")
    kind, value = match.groups("")
    use = int(value) if gpu else 0
    if not use and required:
        raise ValueError("GPU requested for a CPU-only step")
    if use and "CUDA_VISIBLE_DEVICES" in env:
        assigned = devices(env, required)
        if not assigned:
            use = 0
        elif len(assigned) < use:
            raise ValueError("requested more GPUs than the submission mask permits")
    return max(1, use), f"--gpus-per-task={kind}1" if use else "--gres=none"


def hpx_command(args, total):
    # Validation drivers can already supply matching HPX flags to a launcher prefix.
    counts = (f"--hpx:localities={total}", f"--hpx:threads={args.threads}")
    command = [args.command[0]]
    for arg in args.command[1:]:
        if arg in counts:
            continue
        if arg.partition("=")[0] in ("--hpx:localities", "--hpx:node", "--hpx:threads"):
            raise ValueError(f"HPX layout conflicts with the launcher: {arg}")
        command.append(arg)
    command.extend(counts)
    return command


def local_gpus(args, env, ids):
    """Start one directly bound HPX process per GPU on this Linux host."""
    if len(ids) < 2:
        raise ValueError("--local-gpus requires at least two assigned GPUs")
    # Slurm batch shells can export task zero without a step identifier.
    # Reject ambiguous allocations and never fan out inside a parallel step.
    if (any(env.get(k, "batch") != "batch" for k in ("SLURM_STEP_ID", "SLURM_STEPID"))
            or any(k in env for k in ("SLURM_SRUN_COMM_HOST", "OMPI_COMM_WORLD_RANK",
                                      "PMI_RANK", "PMIX_RANK"))
            or any(env.get(k, "0") != "0" for k in ("SLURM_LOCALID", "SLURM_PROCID", "SLURM_NODEID"))):
        raise ValueError("--local-gpus must run outside a parallel step")
    if any(k.startswith("SLURM_") for k in env):
        if (not env.get("SLURM_JOB_ID") or env.get("SLURM_JOB_NUM_NODES") != "1"
                or env.get("SLURM_NNODES", "1") != "1" or not env.get("SLURM_CPUS_ON_NODE")
                or any(k in env for k in ("SLURM_STEP_NUM_TASKS", "SLURM_STEP_TASKS_PER_NODE"))):
            raise ValueError("--local-gpus requires an unambiguous single-node allocation")
    if not hasattr(os, "sched_getaffinity"):
        raise ValueError("--local-gpus requires Linux CPU affinity")
    cpus = sorted(os.sched_getaffinity(0))
    # With one core per rank, HPX service threads compete with the solver
    # and CUDA startup. Reserve a progress CPU only for distributed runs.
    width = args.threads + 1
    limit = number(env.get("SLURM_CPUS_ON_NODE", str(len(cpus))), "CPU count", 1)
    if min(limit, len(cpus)) < width * len(ids):
        raise ValueError("insufficient assigned CPUs for --local-gpus")

    command = hpx_command(args, len(ids))
    if any(a.startswith(("--hpx:ini=hpx.parcel.mpi.enable=",
                         "--hpx:ini=hpx.parcel.tcp.enable=",
                         "--hpx:ini=hpx.parcel.bootstrap=")) for a in command[1:]):
        raise ValueError("--local-gpus selects the HPX parcelport")
    if "--hpx:use-process-mask" not in command:
        command.append("--hpx:use-process-mask")

    def task(index):
        mask = cpus[index * width:(index + 1) * width]
        return ["taskset", "-c", ",".join(map(str, mask)), *command]

    # Launch HPX's MPI parcelport on this host only. All solver data
    # exchanges remain HPX operations. Pass each mask before process startup.
    launcher = env.get("MPIEXEC_EXECUTABLE") or "mpiexec"
    version = subprocess.run([launcher, "--version"], env=env, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if version.returncode or not re.search(r"\(Open MPI\) 5\.", version.stdout):
        raise ValueError("--local-gpus on multiple GPUs requires Open MPI 5")
    child = env.copy()
    child.setdefault("HWLOC_COMPONENTS", "linux,stop")
    child.update(OMPI_MCA_pml="ob1", OMPI_MCA_btl="self,sm")
    command.extend(["--hpx:ini=hpx.parcel.mpi.enable=1", "--hpx:ini=hpx.parcel.bootstrap=mpi"])
    launch = [launcher, "--bind-to", "none", "--map-by", "slot", "--rank-by", "slot"]
    if "SLURM_JOB_ID" not in env:
        launch.extend(["--host", f"localhost:{len(ids)}"])
    for i, device in enumerate(ids):
        if i:
            launch.append(":")
        launch.extend(["-n", "1", "-x", f"CUDA_VISIBLE_DEVICES={device}", *task(i)])
    return os.execvpe(launcher, launch, child)


def launch(args, env):
    mode = env.get("OCTOII_CUDA") or "0"
    if mode not in ("0", "1", "auto"):
        raise ValueError("OCTOII_CUDA must be 0, 1 or auto")
    gpu = mode != "0" or args.bind_only
    required = mode == "1" or args.bind_only
    if args.threads < 1:
        raise ValueError("--threads must be positive")

    if args.local_gpus:
        if not gpu:
            raise ValueError("--local-gpus requires GPU mode")
        return local_gpus(args, env, devices(env, True))

    if args.slurm is not None:
        if env.get("SLURM_STEP_ID", "").isdigit() and "SLURM_LOCALID" in env:
            raise ValueError("refusing nested srun; use --task or --bound-task")
        nodes = number(env["SLURM_JOB_NUM_NODES"], "SLURM_JOB_NUM_NODES", 1)
        count, resource = gpu_request(args.slurm, env, gpu, required)
        if resource == "--gres=none":
            env = bind(env, [], 0, 1)
        command = hpx_command(args, nodes * count)
        step = ["srun", f"--nodes={nodes}", f"--ntasks={nodes * count}",
                f"--ntasks-per-node={count}", f"--cpus-per-task={args.threads}",
                "--kill-on-bad-exit=1", resource,
                sys.executable, str(Path(__file__).resolve()),
                "--task" if resource == "--gres=none" else "--bound-task",
                "--threads", str(args.threads)]
        if args.bind_only:
            step.append("--bind-only")
        # Slurm defines the correct CUDA_VISIBLE_DEVICES on each compute node.
        return os.execvpe(step[0], [*step, "--", *command], env)

    ids = devices(env, required) if gpu else []
    if args.task or args.bound_task:
        index, count, total = placement(env)
        bound = args.bound_task or env.get("SLURM_GPUS_PER_TASK", "").split(":")[-1] == "1"
        if args.bound_task and not ids:
            raise ValueError("Slurm GPU task has no assigned device")
        child = bind(env, ids, index, count, bound)
    else:
        if "SLURM_LOCALID" in env:
            raise ValueError("inside a Slurm step use --task or --bound-task")
        total = max(1, len(ids))
        if total == 1:
            child = bind(env, ids, 0, total)

    command = hpx_command(args, total)
    if not args.task and not args.bound_task and total > 1:
        # Leave CPU placement to the inherited process mask instead of sharing core 0.
        if "--hpx:use-process-mask" not in command and not any(a.startswith("--hpx:bind") for a in command):
            command.append("--hpx:bind=none")
        command.append("--hpx:ini=hpx.parcel.tcp.enable=1")
        return local_group(command, env, ids)
    if "--hpx:use-process-mask" not in command:
        command.append("--hpx:use-process-mask")
    return os.execvpe(command[0], command, child)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--slurm", metavar="GPUS_PER_NODE",
                       help="start a uniform step with [TYPE:]COUNT or auto from SLURM_GPUS_PER_NODE")
    group.add_argument("--local-gpus", action="store_true",
                       help="2+ GPUs on one Linux host with Open MPI 5, reserve one extra CPU per locality")
    group.add_argument("--task", action="store_true", help="bind a task in an existing Slurm step")
    group.add_argument("--bound-task", action="store_true", help="Slurm already assigns one GPU per task")
    parser.add_argument("--threads", type=int, default=1, help="HPX threads per locality")
    parser.add_argument("--bind-only", action="store_true", help="GPU selection for independent solver options")
    parser.add_argument("command", nargs=argparse.REMAINDER, help="path to octoII and its arguments")
    args = parser.parse_args()
    if args.command[:1] == ["--"]:
        args.command.pop(0)
    if not args.command:
        parser.error("supply the octoII executable and application options")
    try:
        return launch(args, os.environ)
    except (KeyError, ValueError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    sys.exit(main())
