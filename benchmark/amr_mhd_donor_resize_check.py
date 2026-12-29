#!/usr/bin/env python3
"""Verify the W8 CT restart across a change in the number of HPX localities."""

import argparse
import filecmp
from pathlib import Path
import struct

from amr_mhd_donor_epochs import window
from amr_mhd_donor_restart_check import SEEDS, audit, summaries
from amr_mhd_donors_check import oracle, path
from amr_mhd_pressure_check import compare
from amr_mhd_stage_check import fields, require


def refused(log, fine, reason):
    # Reject before the first solver call or donor arm. Check the reason,
    # so a launcher failure cannot stand in for a rejected snapshot.
    started = failed = False
    with log.open() as stream:
        for line in stream:
            if line.startswith("Driver "):
                require(not started and fields(line) == dict(fine=str(fine), coarse="0",
                        first="357"), "wrong refusal driver")
                started = True
            if line.startswith("Volume MHD failed "):
                require(started and not failed and reason in line, "wrong refusal reason")
                failed = True
            require(not line.startswith(("Replay ", "RK ", "Arm ", "Vote ", "Audit ",
                                         "CHECKPOINT ", "Work ", "Share ")), "advanced bad seed")
    require(failed, "missing refusal")


def snapshot(file, time, reference=None):
    require(file.stat().st_size == 8 * (1 + 2304 * (90 + 144)), "wrong snapshot size")
    with file.open("rb") as source:
        require(struct.unpack("=d", source.read(8))[0] == time, "wrong snapshot time")
    if reference is not None:
        require(filecmp.cmp(file, reference, shallow=False), "changed snapshot bytes")


def check(previous, serial, owners):
    # Each prefix names a directory with the native files plus adjacent logs.
    # The links must refer to the expected producer, even if bytes coincide.
    old = previous / "full/end.bin"
    new = serial / "one/sheet356.bin"
    require(not old.samefile(new), "missing independent snapshots")
    for directory, seed in ((serial / "shrink", old), (owners / "grow", new)):
        require((directory / "sheet356.bin").samefile(seed) and
                not (directory / "sheet340.bin").exists(), "wrong restart source")
    snapshot(old, SEEDS[356])
    snapshot(new, SEEDS[356], old)
    snapshot(owners / "full/sheet356.bin", SEEDS[356], old)
    snapshot(serial / "one/sheet340.bin", SEEDS[340])
    snapshot(owners / "full/sheet340.bin", SEEDS[340], serial / "one/sheet340.bin")
    refused(serial.with_suffix(".bad_one"), 0, "wrong sheet seed time")
    refused(owners.with_suffix(".bad_two"), 1, "trailing sheet seed data")

    one, shrink = serial.with_suffix(".one"), serial.with_suffix(".shrink")
    full, grow = owners.with_suffix(".full"), owners.with_suffix(".grow")
    clock = audit(one, 340, 1, resize=True)
    for log, start, sites in ((shrink, 356, 1), (full, 340, 2), (grow, 356, 2)):
        require(audit(log, start, sites, resize=True) == clock, "different final clock")
    snapshot(serial / "one/end.bin", clock)
    for directory in (serial / "shrink", owners / "full", owners / "grow"):
        snapshot(directory / "end.bin", clock, serial / "one/end.bin")

    oracle(one, 340)
    oracle(shrink, 356)
    for single, paired, start in ((one, full, 340), (shrink, grow, 356)):
        summaries(single, paired)
        for owner in (0, 1):
            compare(path(single, start, 372), path(paired, start, 372, owner),
                    f"Serial vs {start+1}-372 path {owner}")
    compare(window(previous.with_suffix(".full"), 340, 356), window(full, 340, 356),
            "Previous two-owner history")
    compare(window(one, 356, 372), window(shrink, 356, 372), "Two to one")
    compare(window(full, 356, 372), window(grow, 356, 372), "One to two")
    print("Identical step-356 and step-372 snapshots, final time", clock)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("previous", "serial", "owners"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    check(args.previous, args.serial, args.owners)
