"""Run with python3 -B tests/test_cuda_localities.py. No CUDA, HPX or scheduler needed."""

import contextlib
import io
import os
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import launch_octoii as launcher


def step(mask, local=0, node=0, layout="2(x2)", total=4, **extra):
    return dict(OCTOII_CUDA="1", CUDA_VISIBLE_DEVICES=mask, SLURM_LOCALID=str(local),
                SLURM_STEP_NUM_TASKS=str(total), SLURM_STEP_TASKS_PER_NODE=layout,
                SLURM_NODEID=str(node), SLURM_PROCID=str(2 * node + local),
                SLURM_TASKS_PER_NODE="8(x2)", SLURM_NTASKS="16", **extra)


class Launch(unittest.TestCase):
    def command(self, env, *args):
        argv = ["launch_octoii.py", *args, "--", "my build/octoII", "--run.problem=sod"]
        with patch.dict(os.environ, env, clear=True), patch.object(sys, "argv", argv), \
                patch.object(os, "execvpe", side_effect=lambda exe, cmd, values: (cmd, dict(values))):
            return launcher.main()

    def rejects(self, env, *args):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as caught:
            self.command(env, *args)
        self.assertEqual(caught.exception.code, 2)

    def test_cpu_and_unassigned(self):
        for mode, mask in [(None, "5,6"), ("0", "GPU-a,GPU-b"), ("auto", None),
                           ("auto", ""), ("auto", "-1"), ("auto", "-1,7")]:
            env = {}
            if mode is not None:
                env["OCTOII_CUDA"] = mode
            if mask is not None:
                env["CUDA_VISIBLE_DEVICES"] = mask
            cmd, child = self.command(env)
            self.assertEqual(child["CUDA_VISIBLE_DEVICES"], "")
            self.assertEqual(child["OCTOII_CUDA"], "0")
            self.assertIn("--hpx:localities=1", cmd)
        self.rejects({"OCTOII_CUDA": "1"})
        self.rejects({"OCTOII_CUDA": "1", "CUDA_VISIBLE_DEVICES": ""})

    def test_distinct_masks_on_two_nodes(self):
        for node, devices in enumerate([["3", "1"], ["GPU-bcde", "GPU-aaaa"]]):
            for local, device in enumerate(devices):
                env = step(",".join(devices), local, node)
                cmd, child = self.command(env, "--task", "--threads", "3")
                self.assertEqual(child["CUDA_VISIBLE_DEVICES"], device)
                self.assertEqual(cmd[:2], ["my build/octoII", "--run.problem=sod"])
                self.assertIn("--hpx:threads=3", cmd)
                self.assertIn("--hpx:localities=4", cmd)
                self.assertIn("--hpx:use-process-mask", cmd)
                self.assertFalse(any(arg.startswith("--hpx:node=") for arg in cmd))

    def test_prebound_task_keeps_its_only_device(self):
        for device in ("0", "9", "GPU-abcd", "MIG-1234-4567", "MIG-GPU-abcd/1/2"):
            env = step(device, local=1, node=1)
            _, child = self.command(env, "--bound-task")
            self.assertEqual(child["CUDA_VISIBLE_DEVICES"], device)
            env["SLURM_GPUS_PER_TASK"] = "1"
            _, child = self.command(env, "--task")
            self.assertEqual(child["CUDA_VISIBLE_DEVICES"], device)
        self.rejects(step("0", local=1), "--task")  # no evidence of per-task binding

    def test_cpu_and_gpu_nodes_in_one_step(self):
        env = step("", node=1, layout="2,1", total=3)
        env["OCTOII_CUDA"] = "auto"
        cmd, child = self.command(env, "--task")
        self.assertEqual(child["OCTOII_CUDA"], "0")
        self.assertIn("--hpx:localities=3", cmd)
        env.update(SLURM_NODEID="0", SLURM_LOCALID="1", CUDA_VISIBLE_DEVICES="7,2,-1,4")
        cmd, child = self.command(env, "--task")
        self.assertEqual(child["CUDA_VISIBLE_DEVICES"], "2")
        self.assertEqual(child["OCTOII_CUDA"], "auto")
        self.assertIn("--hpx:localities=3", cmd)

    def test_invalid_visibility_or_shape(self):
        for mask in ("1,1", "3,04", "1,,3", "GPU-ab,GPU-ABCD", "GPU-ab,2",
                     "MIG-ab,MIG-cd", "x", "1,2,3", "0,-1,2"):
            self.rejects(step(mask), "--task")
        for env in (step("1,7", local=2), step("1,7", node=2), step("1,7", total=5),
                    step("1,7", layout="2(x-1)"), step("1,7", local=-1)):
            self.rejects(env, "--task")
        self.rejects(step("1,7"))
        self.rejects({"OCTOII_CUDA": "auto"}, "--task")
        self.rejects({"OCTOII_CUDA": "bad"})
        self.rejects({}, "--threads", "0")

    def test_srun_to_device(self):
        env = dict(OCTOII_CUDA="1", SLURM_JOB_NUM_NODES="2")
        cmd, _ = self.command(env, "--slurm", "2", "--threads", "4")
        self.assertEqual(cmd[0], "srun")
        for flag in ("--nodes=2", "--ntasks=4", "--ntasks-per-node=2", "--gpus-per-task=1",
                     "--cpus-per-task=4", "--kill-on-bad-exit=1"):
            self.assertIn(flag, cmd)
        argv = cmd[cmd.index(sys.executable) + 1:]
        with patch.dict(os.environ, step("GPU-babe", 1, 1), clear=True), \
                patch.object(sys, "argv", argv), patch.object(os, "execvpe") as execute:
            launcher.main()
            exe, actual, child = execute.call_args.args
            self.assertEqual(exe, "my build/octoII")
            self.assertIn("--hpx:localities=4", actual)
            self.assertEqual(child["CUDA_VISIBLE_DEVICES"], "GPU-babe")
        self.rejects(env, "--slurm", "0")
        self.rejects(dict(env, CUDA_VISIBLE_DEVICES=""), "--slurm", "2")
        self.rejects(dict(env, CUDA_VISIBLE_DEVICES="3"), "--slurm", "2")
        self.rejects(dict(env, SLURM_LOCALID="1", SLURM_STEP_ID="0"), "--slurm", "2")
        cmd, child = self.command(dict(env, OCTOII_CUDA="0", CUDA_VISIBLE_DEVICES="0,1"),
                                  "--slurm", "2")
        self.assertIn("--ntasks=2", cmd)
        self.assertIn("--ntasks-per-node=1", cmd)
        self.assertIn("--gres=none", cmd)
        self.assertEqual(child["CUDA_VISIBLE_DEVICES"], "")

    def test_driver_prefix(self):
        flags = ["--hpx:localities=4", "--hpx:threads=1", "--hpx:use-process-mask"]
        argv = ["launch_octoii.py", "--task", "octoII", *flags, "--amr.distributed=true"]
        with patch.dict(os.environ, step("3,7", 1, 1), clear=True), \
                patch.object(sys, "argv", argv), patch.object(os, "execvpe") as execute:
            launcher.main()
            _, command, child = execute.call_args.args
            for flag in flags:
                self.assertEqual(command.count(flag), 1)
            self.assertIn("--amr.distributed=true", command)
            self.assertEqual(child["CUDA_VISIBLE_DEVICES"], "7")
            argv[3] = "--hpx:localities=2"
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                launcher.main()
            self.assertEqual(execute.call_count, 1)

    def test_typed_allocation(self):
        env = dict(OCTOII_CUDA="1", SLURM_JOB_NUM_NODES="3", SLURM_GPUS_PER_NODE="a100:2")
        for spec in ("auto", "a100:2"):
            cmd, _ = self.command(env, "--slurm", spec)
            self.assertIn("--gpus-per-task=a100:1", cmd)
            self.assertIn("--ntasks=6", cmd)
        _, child = self.command(step("0", local=1, SLURM_GPUS_PER_TASK="a100:1"), "--task")
        self.assertEqual(child["CUDA_VISIBLE_DEVICES"], "0")
        self.rejects(env, "--slurm", "-1")
        self.rejects(env, "--slurm", "a100:2,v100:2")
        del env["SLURM_GPUS_PER_NODE"]
        self.rejects(env, "--slurm", "auto")

    def test_independent_solver_flag(self):
        env = dict(OCTOII_CUDA="0", CUDA_VISIBLE_DEVICES="GPU-aabb")
        _, child = self.command(env, "--bind-only")
        self.assertEqual(child, env)

    def test_local_gpus_masks(self):
        env = dict(OCTOII_CUDA="1", CUDA_VISIBLE_DEVICES="GPU-42,GPU-137",
                   SLURM_LOCALID="0", SLURM_STEP_ID="batch", SLURM_JOB_NUM_NODES="1",
                   SLURM_JOB_ID="42", SLURM_CPUS_ON_NODE="4",
                   MPIEXEC_EXECUTABLE="/path to/openmpi/mpiexec")
        with patch.object(os, "sched_getaffinity", return_value={1, 3, 5, 7}, create=True), \
                patch.object(subprocess, "run") as version:
            version.return_value = subprocess.CompletedProcess([], 0, "mpiexec (Open MPI) 5.0.11")
            cmd, child = self.command(env, "--local-gpus")
            self.assertEqual(cmd[0], env["MPIEXEC_EXECUTABLE"])
            self.assertEqual(cmd.count(":"), 1)
            for i, (device, mask) in enumerate([("GPU-42", "1,3"), ("GPU-137", "5,7")]):
                part = cmd[:cmd.index(":")] if not i else cmd[cmd.index(":") + 1:]
                self.assertIn("CUDA_VISIBLE_DEVICES=" + device, part)
                self.assertEqual(part[part.index("taskset") + 2], mask)
                self.assertIn("--hpx:localities=2", part)
                self.assertIn("--hpx:threads=1", part)
                self.assertIn("--hpx:use-process-mask", part)
                self.assertIn("--hpx:ini=hpx.parcel.bootstrap=mpi", part)
            self.assertEqual(child["OMPI_MCA_btl"], "self,sm")
            self.assertEqual(child["OMPI_MCA_pml"], "ob1")
            self.rejects(env, "--local-gpus", "--threads", "2")
            self.rejects(dict(env, SLURM_CPUS_ON_NODE="3"), "--local-gpus")
            self.rejects(step("1,2"), "--local-gpus")
            self.rejects(dict(env, SLURM_STEP_ID="0"), "--local-gpus")
            self.rejects(dict(env, SLURM_JOB_NUM_NODES="2"), "--local-gpus")
            self.rejects(dict(env, OMPI_COMM_WORLD_RANK="1"), "--local-gpus")
            self.rejects(dict(env, OCTOII_CUDA="0"), "--local-gpus")
            self.rejects(dict(env, CUDA_VISIBLE_DEVICES=""), "--local-gpus")
            self.assertEqual(version.call_count, 1)
            version.return_value = subprocess.CompletedProcess([], 0, "mpiexec (Open MPI) 4.1")
            self.rejects(env, "--local-gpus")

    def test_qb_batch_shell(self):
        # The batch shell exports local task zero but no SLURM_STEP_ID.
        env = dict(OCTOII_CUDA="1", CUDA_VISIBLE_DEVICES="0,1", SLURM_LOCALID="0",
                   SLURM_JOB_ID="42", SLURM_JOB_NUM_NODES="1", SLURM_CPUS_ON_NODE="64")
        with patch.object(os, "sched_getaffinity", return_value={0, 1, 2, 3}, create=True), \
                patch.object(subprocess, "run") as version:
            version.return_value = subprocess.CompletedProcess([], 0, "mpiexec (Open MPI) 5.0.11")
            cmd, _ = self.command(env, "--local-gpus")
            self.assertEqual(cmd.count("taskset"), 2)
            self.rejects(dict(env, SLURM_STEPID="3"), "--local-gpus")
            self.rejects(dict(env, SLURM_STEP_ID="0"), "--local-gpus")
            self.rejects(dict(env, SLURM_LOCALID="1"), "--local-gpus")
            self.rejects(dict(env, SLURM_PROCID="2"), "--local-gpus")
            self.rejects(dict(env, SLURM_SRUN_COMM_HOST="node"), "--local-gpus")
            self.rejects(dict(env, PMIX_RANK="0"), "--local-gpus")
            self.rejects(dict(env, SLURM_STEP_ID="batch", SLURM_STEPID="1"), "--local-gpus")
            self.rejects(dict(env, SLURM_JOB_ID=""), "--local-gpus")
            self.rejects(dict(env, SLURM_NNODES="2"), "--local-gpus")
            self.rejects(dict(env, SLURM_STEP_NUM_TASKS="2"), "--local-gpus")
            self.rejects(dict(env, SLURM_CPUS_ON_NODE=""), "--local-gpus")
            self.assertEqual(version.call_count, 1)
            self.command(dict(env, SLURM_STEP_ID="batch", SLURM_STEPID="batch"), "--local-gpus")
            self.command(dict(env, SLURM_STEPID="batch"), "--local-gpus")

    def test_local_gpus_requires_multiple_devices(self):
        with patch.object(subprocess, "run") as version:
            for mask in ("3", "GPU-42", "0,-1,1"):
                env = dict(OCTOII_CUDA="1", CUDA_VISIBLE_DEVICES=mask)
                self.rejects(env, "--local-gpus")
                self.rejects(dict(env, OCTOII_CUDA="auto"), "--local-gpus")
                self.rejects(dict(env, OCTOII_CUDA="0"), "--local-gpus", "--bind-only")
            version.assert_not_called()

    def test_local_exec(self):
        # These children print their environment and flags. They never load HPX or CUDA.
        probe = 'import os, sys; print(os.environ["CUDA_VISIBLE_DEVICES"], *sys.argv[1:])'
        cmd = [sys.executable, "-B", str(ROOT / "launch_octoii.py"), "--",
               sys.executable, "-B", "-c", probe, "literal value"]
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=5, check=True,
                                env=dict(OCTOII_CUDA="1", CUDA_VISIBLE_DEVICES="7,2"))
        rows = sorted(result.stdout.splitlines())
        self.assertEqual(len(rows), 2)
        for row, device, index in zip(rows, ["2", "7"], [1, 0]):
            self.assertTrue(row.startswith(f"{device} literal value "))
            self.assertIn("--hpx:localities=2", row)
            self.assertIn(f"--hpx:node={index}", row)


if __name__ == "__main__":
    unittest.main()
