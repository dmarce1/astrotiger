"""Run a two-locality HPX check on loopback, using the CI TCP parcelport."""
from contextlib import ExitStack
import socket
import subprocess
import sys
import time


def main():
    with socket.socket() as console, socket.socket() as worker:
        console.bind(("127.0.0.1", 0))
        worker.bind(("127.0.0.1", 0))
        ports = [console.getsockname()[1], worker.getsockname()[1]]
    # Retain the solver arguments and let HPX do all communication.
    command = [arg for arg in sys.argv[1:] if arg != "--hpx:ini=hpx.parcel.mpi.enable=1"]
    command += ["--hpx:bind=none", f"--hpx:agas=127.0.0.1:{ports[0]}",
                "--hpx:ini=hpx.parcel.bootstrap=tcp", "--hpx:ini=hpx.parcel.tcp.enable=1",
                "--hpx:ini=hpx.parcel.mpi.enable!=0", "--hpx:ini=hpx.parcel.lci.enable!=0",
                "--hpx:ini=hpx.parcel.lcw.enable!=0"]
    with ExitStack() as stack:
        children = []
        for role, port in zip(("console", "worker"), ports):
            child = subprocess.Popen(command + [f"--hpx:{role}", f"--hpx:hpx=127.0.0.1:{port}"])
            children.append(child)
            stack.callback(child.wait)
            stack.callback(child.kill)
        deadline = time.monotonic() + 120
        while time.monotonic() < deadline:
            status = [child.poll() for child in children]
            if any(status):
                raise RuntimeError(f"HPX failed with locality statuses {status}")
            if None not in status:
                return
            time.sleep(.05)
        raise TimeoutError("HPX loopback check exceeded two minutes")


if __name__ == "__main__":
    main()
