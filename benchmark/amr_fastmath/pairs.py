import csv
import statistics
import subprocess
import sys

def run(which):
    values = {}
    for line in subprocess.check_output([which + "/sphere", "time"], text=True).splitlines():
        case, ns, check = line.split()
        assert int(ns) > 0
        values[case] = int(ns), check
    assert len(values) == 6
    return values

def pairs(count):
    ref = {k: v[1] for k,v in run("fixed").items()}
    assert ref == {k: v[1] for k,v in run("reuse").items()}
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("pair", "first", "case", "fixed_ns", "reuse_ns"))
    for pair in range(count):
        first = "fixed" if pair % 2 == 0 else "reuse"
        order = [first, "reuse" if first == "fixed" else "fixed"]
        result = {k: run(k) for k in order}
        for case, expected in ref.items():
            base, trial = (result[k][case] for k in ("fixed", "reuse"))
            assert expected == base[1] == trial[1]
            out.writerow((pair+1, first, case, base[0], trial[0]))
        sys.stdout.flush()

def report(path):
    samples = {}
    with open(path) as src:
        for r in csv.DictReader(src):
            samples.setdefault(r["case"], []).append(int(r["fixed_ns"])/int(r["reuse_ns"]))
    for k, data in samples.items():
        print(k, len(data), "wins", sum(x>1 for x in data),
              "median", round(statistics.median(data), 5),
              "fixed-first", round(statistics.median(data[::2]), 5),
              "reuse-first", round(statistics.median(data[1::2]), 5))

if __name__ == "__main__":
    if sys.argv[1].endswith(".csv"):
        report(sys.argv[1])
    else:
        pairs(int(sys.argv[1]))
