#!/usr/bin/env python3
"""Run with HPX's installed launcher and avoid duplicating its runtime flags."""
import fcntl
import os
from pathlib import Path
import shutil
import sys

if "MHD_PIN_WORKERS" in os.environ and sys.argv[1] == "--pin":
    # Exclusive placement without querying a transport-specific rank.
    for cpu in map(int, os.environ["MHD_PIN_WORKERS"].split(",")):
        if cpu not in os.sched_getaffinity(0):
            raise RuntimeError("CPU outside granted process mask")
        lock = open(Path(__file__).with_name("pin." + str(cpu)), "a")
        try:
            fcntl.flock(lock, fcntl.LOCK_NB | fcntl.LOCK_EX)
        except BlockingIOError:
            lock.close()
            continue
        os.set_inheritable(lock.fileno(), True)
        os.sched_setaffinity(0, {cpu})
        os.execv(sys.argv[2], sys.argv[2:])
    raise RuntimeError("no spare assigned worker CPU")

launcher = os.environ.get("HPX_RUN") or shutil.which("hpxrun.py")
if not launcher:
    raise RuntimeError("Set HPX_RUN to the installed hpxrun.py")
args = [launcher, "-r", "mpi", "-p", "mpi",
        "-l", os.environ["SITES"], "-t", os.environ.get("THREADS", "1"), "--"]
if "MHD_PIN_WORKERS" in os.environ:
    args += [str(Path(__file__).resolve()), "--pin"]
args += [a for a in sys.argv[1:] if not a.startswith(("--hpx:localities=", "--hpx:threads=",
                                                       "--hpx:ini=hpx.parcel."))]
os.environ["OMPI_MCA_hwloc_base_binding_policy"] = "none"
os.execv(args[0], args)
