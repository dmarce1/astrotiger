"""Generate net90's read-only data and the corrected reaction/Jacobian expressions.

The pinned Fortran repeats ten alpha-chain blocks. Retain a loop over these
blocks and preserve the upstream expression order within each.
Only the independent algebraic assignments are translated. The integrator,
screening, rates, matrix representation and solve are shared CPU/CUDA C++.
"""

from pathlib import Path
import re
import struct
import sys


def corrected_equations(source):
    text = (source / "net90.f90").read_text()
    # Include both free-nucleon captures in dYe/dt and its Jacobian, as in
    # the proton and neutron equations.
    changes = (
        ("f(iso)=-effe*y(2)", "f(iso)=-effe*y(2)+effp*y(3)"),
        ("fp(iso)=-deffe*y(2)", "fp(iso)=-deffe*y(2)+deffp*y(3)"),
        ("phi(2,iso)=-delta*(deffedYe*y(3)-deffpdYe*y(2))",
         "phi(2,iso)=delta*(deffedYe*y(2)-deffpdYe*y(3))"),
        ("phi(iso,iso)=1.d0+delta*deffedYe*y(2)",
         "phi(iso,3)=-delta*effp\n      phi(iso,iso)=1.d0+phi(2,iso)"),
    )
    for before, after in changes:
        if text.count(before) != 1:
            raise ValueError(f"Unexpected net90 version at {before!r}")
        text = text.replace(before, after)
    return text


def statements(text):
    lines = (line.split("!", 1)[0].strip().lower() for line in text.splitlines())
    body = re.sub(r"&\s*\n\s*&?", "", "\n".join(lines))
    return [re.sub(r"\s+", "", line) for line in body.splitlines() if line]


def literal(token):
    if re.fullmatch(r"[+-]?\d+", token):
        return str(int(token))
    value = float(token.replace("d", "e"))
    if "d" not in token:
        # Unsuffixed reals in a Fortran DATA statement are rounded to default
        # REAL before conversion to DOUBLE PRECISION (including two BEs).
        value = struct.unpack("f", struct.pack("f", value))[0]
    return repr(value)


def tables(source):
    params = {}
    for line in statements((source / "nuclear90_module.f90").read_text()):
        if line.startswith("data("):
            name, raw = re.fullmatch(r"data\(+(\w+)\([^/]+/(.+)/", line).groups()
            params[name] = list(map(literal, raw.split(",")))

    def row(values):
        return "{" + ", ".join(map(str, values)) + "}"

    def array(name, start, end, columns=1):
        values = params[name]
        if len(values) != (end - start + 1) * columns:
            raise ValueError(f"Unexpected net90 dimensions for {name}")
        if columns == 1:
            return row(["0"] * start + values)
        rows = ["{}"] * start
        for i in range(0, len(values), columns):
            rows.append(row(["0"] + values[i:i + columns]))
        return "{\n" + ",\n".join(rows) + "\n}"

    arrays = [array(name, 1, 91) for name in ("a", "z", "be")]
    indices = ("target", "final", "target1", "target2", "final1", "final2")
    arrays.extend(array(name, 1, 161) for name in indices)
    arrays.extend([array("fit", 8, 161, 8), array("choose", 7, 90, 24), array("q", 8, 161)])

    records = list(struct.iter_unpack("<i14di", (source / "TableratesFFNT9_corr.dat").read_bytes()))
    if len(records) != 41 * 51 or any(r[0] != 112 or r[-1] != 112 for r in records):
        raise ValueError("Invalid net90 capture table")
    arrays.append(row([0] + [r[1] for r in records[::51]]))
    arrays.append(row([0] + [r[2] for r in records[:51]]))
    arrays.append("{{},\n" + ",\n".join(row((0,) + r[3:-1]) for r in records) + "\n}")
    return "{\n" + ",\n".join(arrays) + "\n}\n"


def convert(line):
    if not re.fullmatch(r"(?:f|fp|phi)\([\w,]+\)=[\w.+*(),-]+", line):
        raise ValueError(f"Unexpected net90 assignment {line!r}")
    line = re.sub(r"\by\((\w+)\)\*\*([23])\.d0",
                  lambda m: "(" + "*".join([f"y({m[1]})"] * int(m[2])) + ")", line)
    if "**" in line:
        raise ValueError(f"Unhandled power in {line!r}")
    line = re.sub(r"(\d\.?\d*)d0\b", r"\1", line)
    line = re.sub(r"\b(f|fp|y|eff|deff|l|dl)\((\w+)\)", r"\1[\2]", line)
    line = re.sub(r"\b(eff|deff|l|dl|effe|effp|deffe|deffp)\b", r"r.\1", line)
    line = re.sub(r"\b(deff[ep]d)ye\b", r"r.\1Ye", line)
    return line.replace("=", " = ") + ";"


def equations(text):
    body = statements(text)
    inner, link, outer = [], [], []
    for name, stop in (("myfunc", "return"), ("myfuncprima", "return"),
                       ("phicalc", "kbt=kb*temp")):
        i = next(i for i, s in enumerate(body) if s.startswith(f"subroutine{name}("))
        begin = body.index("dowhile(ant.le.81)", i) + 1
        last = body.index("ant=a9", begin)
        advance = body.index("a8=a16", last)
        end = body.index("enddo", advance) + 1
        if body[last + 1] != "if(ant.eq.81)exit":
            raise ValueError(f"Unexpected last block in {name}")
        inner.extend(body[begin:last])
        link.extend(body[last + 2:advance])
        outer.extend(body[end:body.index(stop, end)])

    # These are the index recurrences shared by all three Fortran routines.
    strides = {i: 8 for i in range(8, 21)}
    strides.update({i: 4 for i in range(88, 92)})
    strides.update({i: 1 for i in (128, 129, 138, 139, 148, 149)})

    # Check the compressed storage invariant for every matrix access, including
    # reads of the partial Jacobian while assembling subsequent contributions.
    for block in range(10):
        index = {f"a{i}": i + stride * block for i, stride in strides.items()}
        index.update(ant=7 if block == 0 else 1 + 8 * block, iso=91)
        for line in inner + (link if block != 9 else []) + outer:
            for a, b in re.findall(r"phi\((\w+),(\w+)\)", line):
                i, j = (int(key) if key.isdigit() else index[key] for key in (a, b))
                if not (1 <= i <= 91 and 1 <= j <= 91 and (min(i, j) <= 6 or abs(i - j) <= 11)):
                    raise ValueError(f"Jacobian entry {i},{j} outside net90 band")

    code = ["#if defined(__CUDA_ARCH__)", "#pragma unroll 1", "#endif",
            "    for (int block = 0; block < 10; ++block) {",
            "        int const ant = block == 0 ? 7 : 1 + 8 * block;"]
    for i, stride in strides.items():
        code.append(f"        int const a{i} = {i} + {stride} * block;")
    code.extend("        " + convert(line) for line in inner)
    code.append("        if (block == 9) break;")
    code.extend("        " + convert(line) for line in link)
    code.append("    }")
    code.extend("    " + convert(line) for line in outer)
    return "\n".join(code) + "\n"


if __name__ == "__main__":
    src, out = map(Path, sys.argv[1:])
    out.mkdir(parents=True, exist_ok=True)
    rhs = equations(corrected_equations(src))
    (out / "gpu90_tables.inc").write_text(tables(src))
    (out / "gpu90_rhs.inc").write_text(rhs)
