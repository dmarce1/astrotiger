"""One-factor comparisons against the production HPX 2.0.0 configuration."""

import hashlib
import re
import shlex
from pathlib import Path

RELEASE = "c8a2b59c1100ac975222927b2a85192f406e1ba2"
# Git blob IDs from the release. Check the installed headers as well as the
# advertised version because local patches can leave the commit macro intact.
HEADERS = {
    "config.hpp": "fecf17898a8dae8f1870c39f9b2b02115f12d5f0",
    "parallel/algorithms/sort.hpp": "071ec1602515d32aa771781ac946c0c0389e6532",
    "parallel/algorithms/nth_element.hpp": "7d70cbd9b787a4d605f9c5d8071dac7bb33dceff",
    "execution/detail/async_launch_policy_dispatch.hpp": "a892d33c67616b4c14f54c8509b530f671d70650",
    "async_distributed/detail/async_implementations.hpp": "ee6805f37e919518c49a9796fcfc5c8afc759951",
    "schedulers/thread_queue.hpp": "141a8df2dc42a19778a01a568606adbf0fe27a11",
    "schedulers/local_priority_queue_scheduler.hpp": "3f37bcb7c1cbc77cad9431455e40ab105650f338",
    "parcelset/encode_parcels.hpp": "7f5bc87ac22b7b9551e4dfa7cd0af5dac5fb6040",
    "parcelset/parcelport_impl.hpp": "94580389f9809245dee01a6dcf1d384ef61cbad0",
    "parcelport_mpi/receiver.hpp": "abdb8a3adb8969c9043e1950d7992b5c48050a92",
}
QUEUE = "hpx.thread_queue."
PORT = "hpx.parcel.mpi."
THRESHOLD = PORT + "zero_copy_serialization_threshold"
DEFAULT = {
    QUEUE + "init_threads_count": "10",
    QUEUE + "cached_threads_count": "1000",
    QUEUE + "min_delete_count": "10",
    QUEUE + "max_terminated_threads": "100",
    QUEUE + "min_tasks_to_steal_pending_early": "4",
    QUEUE + "min_tasks_to_steal_staged_early": "10",
    QUEUE + "idle_loop_count_steal_staged": "30",
    "hpx.scheduler": "local-priority-fifo",
    "hpx.stacks.small_size": "1048576",
}
TRIALS = {
    "init0": {QUEUE + "init_threads_count": "0"},
    "init1": {QUEUE + "init_threads_count": "1"},
    "cache8": {QUEUE + "cached_threads_count": "8"},
    "cache1": {QUEUE + "cached_threads_count": "1"},
    "delete": {QUEUE + "min_delete_count": "1", QUEUE + "max_terminated_threads": "1"},
    "background": {"hpx.max_background_threads": "2"},
    "request": {"hpx.scheduler": "local-workrequesting-fifo"},
    "static": {"hpx.scheduler": "static-priority"},
    "lifo": {"hpx.scheduler": "local-priority-lifo"},
    "placement": {"hpx.bind": "scatter"},
    "pending": {QUEUE + "min_tasks_to_steal_pending_early": "1"},
    "staged": {QUEUE + "min_tasks_to_steal_staged_early": "1"},
    "delay": {QUEUE + "idle_loop_count_steal_staged": "1"},
    "copy1024": {THRESHOLD: "1024"},
    "copy512": {THRESHOLD: "512"},
}


def comparison(name, workers, sites, unbound):
    if workers < 1 or sites < 1:
        raise ValueError("positive workers and localities required")
    if name == "background" and (sites == 1 or workers <= 2):
        raise ValueError("background needs networking and more than two workers per locality")
    if name.startswith("copy") and sites == 1:
        raise ValueError("parcelport threshold needs a distributed launch")
    if name in ("pending", "staged", "delay", "request", "lifo", "static", "placement") and workers == 1:
        raise ValueError("use multiple workers for scheduling and placement")
    if name == "placement" and unbound:
        raise ValueError("cannot vary placement with binding disabled")
    common = [f"--hpx:threads={workers}", "--hpx:use-process-mask"]
    base = DEFAULT | {"hpx.os_threads": str(workers), "hpx.localities": str(sites),
                      "hpx.max_background_threads": str(workers),
                      "hpx.use_process_mask": "1", "hpx.bind": "none" if unbound else "balanced"}
    if sites > 1:
        common += [f"--hpx:localities={sites}", f"--hpx:ini={PORT}enable=1"]
        base.update({PORT + "enable": "1", PORT + "array_optimization": "1",
                     PORT + "zero_copy_optimization": "1", THRESHOLD: "8192"})
        if name == "background":
            base.update({PORT + "multithreaded": "1", PORT + "background_threads": "-1"})
    if unbound:
        common.append("--hpx:bind=none")
    if name == "placement":
        base["hpx.bind"] = "compact"
    flags = {"hpx.scheduler": "--hpx:queuing=", "hpx.bind": "--hpx:bind="}
    delta = [flags.get(key, f"--hpx:ini={key}=") + value for key, value in TRIALS[name].items()]
    return {"control": (common + (["--hpx:bind=compact"] if name == "placement" else []), base),
            name: (common + delta, base | TRIALS[name])}


def check_config(output, expected):
    # HPX prints the unexpanded expression first, then the value. Keep only
    # the requested settings. The full dump can include environment strings.
    found, sections = {}, []
    for line in output.splitlines():
        match = re.fullmatch(r"( +)\[([^]]+)\]", line)
        if match:
            sections[len(match[1]) // 2 - 1:] = [match[2]]
            continue
        entry = re.fullmatch(r" +'([^']+)' : '(.*)'", line)
        if entry:
            key = ".".join([*sections, entry[1]])
            if key in expected:
                found[key] = entry[2].rsplit("' -> '", 1)[-1]
    wrong = {k: (found.get(k), v) for k, v in expected.items() if found.get(k) != v}
    if wrong:
        raise ValueError(f"HPX configuration mismatch (observed, required) {wrong}")
    if PORT + "enable" in expected:
        active = re.findall(r"^parcel port: ([^,]+), enabled,", output, re.M)
        if active != ["mpi"]:
            raise ValueError(f"unexpected active HPX parcelports {active}")
    return found


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def placement(ranks, workers, unbound):
    """Compare the physical PU indices, independent of process startup order."""
    result = {}
    allocated = set()
    for rank in ranks:
        mask = tuple(rank["mask"])
        if len(mask) < workers or allocated.intersection(mask):
            raise ValueError("each locality needs a disjoint mask with room for all workers")
        allocated.update(mask)
        lines = "\n".join(rank["bindings"])
        site = re.search(r"locality: (\d+)", lines)
        if unbound:
            if len(ranks) > 1 and not site:
                raise ValueError("missing locality in parcelport report")
            result[mask] = (int(site[1]) if site else 0, ())
            continue
        bindings = re.findall(r"(\d+): PU (?:L#\d+)?\(P#(\d+)\)", lines)
        cpus = tuple(int(pu) for _, pu in bindings)
        if (not site or [int(w) for w, _ in bindings] != list(range(workers))
                or len(set(cpus)) != workers or not set(cpus).issubset(mask)):
            raise ValueError(f"unexpected worker bindings {lines}")
        result[mask] = (int(site[1]), cpus)
    if {site for site, _ in result.values()} != set(range(len(ranks))):
        raise ValueError("expected distinct consecutive HPX locality IDs")
    return result


def check_build(driver, main_command):
    command = shlex.split(main_command)
    includes = []
    for i, token in enumerate(command):
        if token in ("-I", "-isystem"):
            includes.append(Path(command[i + 1]) / "hpx")
        elif token.startswith("-I"):
            includes.append(Path(token[2:]) / "hpx")

    def header(rel):
        for directory in includes:
            if (directory / rel).is_file():
                return directory / rel
        raise ValueError(f"missing HPX header {rel} for {driver}")

    defines = header("config/defines.hpp")
    if f'#define HPX_HAVE_GIT_COMMIT "{RELEASE}"' not in defines.read_text():
        raise ValueError(f"expected HPX 2.0.0 release {RELEASE}")
    for rel, expected in HEADERS.items():
        path = header(rel)
        data = path.read_bytes()
        if hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest() != expected:
            raise ValueError(f"modified HPX header {path}")
    prefix = defines.resolve().parents[3]
    cache = next(prefix.glob("lib*/cmake/HPX/HPXCacheVariables.cmake"))
    settings = dict(re.findall(r"set\(HPX_(?:WITH_)?(\w+) ([^)\n]*)\)", cache.read_text()))
    return prefix, {k: settings.get(k) for k in (
        "MALLOC", "ALLOCATOR_SUPPORT_WITH_CACHING", "APEX", "PARCELPORT_MPI",
        "PARCELPORT_COUNTERS", "THREAD_STEALING_COUNTS", "THREAD_IDLE_RATES",
        "THREAD_QUEUE_WAITTIME", "WORK_REQUESTING_SCHEDULERS", "THREAD_STACK_MMAP")}
