"""Audit saved OctoII catalog JSON or GoogleTest XML without launching a solver."""

import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET


def catalog(text):
    data = json.loads(text)
    if data["schema"] != 1 or data["distributed_amr_basis"] != "dispatch":
        raise ValueError("unexpected catalog schema or AMR semantics")
    rows = {}
    for row in data.pop("problems"):
        name = row["name"]
        if not name or name in rows or not row["driver"]:
            raise ValueError(f"missing or duplicate catalog entry {name!r}")
        if row["distributed_amr"] != bool(row["distributed_amr_layouts"]):
            raise ValueError(f"inconsistent AMR layout for {name}")
        if row["available"] and min(row["default_order"], row["default_width"]) <= 0:
            raise ValueError(f"invalid default mesh for {name}")
        rows[name] = row
    if not rows or not data["build"]:
        raise ValueError("empty catalog or build metadata")
    return data, rows


def gtest(text):
    report = ET.fromstring(text)
    rows = {}
    for case in report.findall("testsuite/testcase"):
        key = case.attrib["classname"] + "." + case.attrib["name"]
        if key in rows:
            raise ValueError(f"duplicate test {key}")
        if (case.get("status") != "run" or case.get("result") != "completed"
                or any(case.find(tag) is not None for tag in ("failure", "error", "skipped"))):
            raise ValueError(f"test did not pass: {key}")
        rows[key] = case.get("type_param"), case.get("value_param")
    if report.tag != "testsuites" or not rows or len(rows) != int(report.attrib["tests"]):
        raise ValueError("missing tests or incomplete GoogleTest XML")
    if any(int(report.get(tag, 0)) for tag in ("failures", "errors", "disabled", "skipped")):
        raise ValueError("report includes failures or unexecuted tests")
    return {}, rows


def compare(reference, candidate):
    meta, before = reference
    other, after = candidate
    if meta != other:
        raise ValueError("build or catalog metadata changed")
    changed = sorted(key for key in before.keys() | after.keys() if before.get(key) != after.get(key))
    if changed:
        raise ValueError(f"{len(changed)} added, lost or changed entries: {', '.join(changed)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("format", choices=["catalog", "gtest"])
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path, nargs="?")
    args = parser.parse_args()
    parse = catalog if args.format == "catalog" else gtest
    try:
        baseline = parse(args.baseline.read_text())
        if args.candidate:
            compare(baseline, parse(args.candidate.read_text()))
    except (ET.ParseError, OSError, KeyError, TypeError, ValueError) as error:
        parser.error(str(error))
    status = "matched" if args.candidate else "audited baseline"
    print(f"{status}: {len(baseline[1])} {args.format} entries")
