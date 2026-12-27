from pathlib import Path
import sys

for variant in ("original", sys.argv[1] if len(sys.argv) > 1 else "shuffle"):
    for path in Path("b-main/ptx_" + variant).glob("*.ptx"):
        for entry in path.read_text().split(".entry ")[1:]:
            name = entry.partition("(")[0]
            if "dgM1" not in name and "scatterM1" not in name:
                continue
            body = entry.partition("\n}")[0]
            print(variant, name, {op:body.count(op) for op in
                ("sqrt.rn.f64", "div.rn.f64", "shfl.sync.idx", "st.local", "ld.local")})
