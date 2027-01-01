"""Prepare the pinned net90 sources without writing to the dependency tree."""

from pathlib import Path
import re
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import physical_constants as pc


def replace(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Unexpected net90 version at {old!r}")
    return text.replace(old, new)


def module(source):
    # Convert the upstream Fortran sequential file into initialized module
    # data. No cwd assumptions, unit numbers, or file reads in HPX workers.
    records = list(struct.iter_unpack("<i14di", (source / "TableratesFFNT9_corr.dat").read_bytes()))
    if len(records) != 41 * 51 or any(row[0] != 112 or row[-1] != 112 for row in records):
        raise ValueError("Invalid net90 capture table")
    lines = []

    def data(name, values):
        lines.append(f"      data {name} / &")
        lines.append(", &\n".join(f"        {v:.17e}".replace("e", "d") for v in values) + " /")

    data("logtemp_rates", [row[1] for row in records[::51]])
    data("logrhoYe_rates", [row[2] for row in records[:51]])
    for i, row in enumerate(records, 1):
        data(f"(data_rate({i}, j),j=1,nc)", row[3:-1])
    end = "    END MODULE nuclear90_module"
    constants = {
        "pi": pc.PI, "na": pc.AVOGADRO, "kb": pc.BOLTZMANN,
        "e_charge": pc.ELEMENTARY_CHARGE, "e2": pc.ELEMENTARY_CHARGE_SQUARED,
        "MeV2erg": pc.MEGA_ELECTRON_VOLT, "MeVperparticle2erg": pc.MOLAR_ENERGY_PER_MEV,
    }
    text = (source / "nuclear90_module.f90").read_text()
    for name, value in constants.items():
        number = f"{value:.16e}".replace("e", "d")
        text, count = re.subn(rf"(PARAMETER::{name}=)[^!\n]*", rf"\g<1>{number} ", text)
        if count != 1:
            raise ValueError(f"Unexpected net90 constant declaration: {name}")
    return replace(text, end, "\n".join(lines + [end]))


def solver(source):
    text = (source / "net90.f90").read_text()
    # Return control to the caller on failed Newton iterations. The original
    # program can STOP or force acceptance of a diverging correction.
    text = replace(text, "      dUedYe=dUedYein", """      dUedYe=dUedYein
      correction=1.d0
      vindep=0.d0
      vindepold=0.d0""")
    text = replace(text, """         print *,'Wrong theta value!'
         print *,'0 < Theta <= 1'
         stop""", "         k_iter=-1\n         return")
    text = replace(text, """               write(*,*) 'Zero row in the matrix...!!'
               stop""", "               k_iter=-1\n               return")
    text = replace(text, "         ye=y(iso)", """         ye=y(iso)
         if (.not.(temp.ge.1.d7.and.temp.le.1.d11.and.rho*ye.ge.1.d6.and.rho*ye.le.1.d11)) then
            k_iter=-1
            return
         endif""")
    text = replace(text, "call eigen(iso,vindep,vindep)", "norm=vindep\n         call eigen(iso,norm,vindep)")
    text = replace(text, """            vindep(:)=vindep(:)*0.21d0
            correction=NR_limit/1.d6 !1.d-16""", "            k_iter=-1\n            return")
    text = replace(text, "if(isnan(vindep(1)))print *,val2,norm(1)", """if (.not.(correction.le.huge(correction))) then
            k_iter=-1
            return
         endif""")

    # A zero multiplier skips only its own row in the dense upper left block.
    text = replace(text, "if(phi(j,jbal).eq.0.)goto 3000", "if(phi(j,jbal).eq.0.)goto 3001")

    # Both free-nucleon captures already occur in the p and n equations.
    # Enforce dYe/dt = -lambda_e Yp + lambda_pos Yn and the same derivatives
    # in the Jacobian. The two neutrino loss terms multiply different Y's.
    text = replace(text, "f(iso)=-effe*y(2)", "f(iso)=-effe*y(2)+effp*y(3)")
    text = replace(text, "fp(iso)=-deffe*y(2)", "fp(iso)=-deffe*y(2)+deffp*y(3)")
    text = replace(text, "phi(2,iso)=-delta*(deffedYe*y(3)-deffpdYe*y(2))",
                   "phi(2,iso)=delta*(deffedYe*y(2)-deffpdYe*y(3))")
    text = replace(text, "phi(iso,iso)=1.d0+delta*deffedYe*y(2)",
                   "phi(iso,3)=-delta*effp\n      phi(iso,iso)=1.d0+phi(2,iso)")
    text = replace(text, "do i=3,iso-1\n            vindep(1)", "do i=4,iso-1\n            vindep(1)")
    text = replace(text, "theta*delta*(Eneutr+Eaneutr))*(y_out(2)-y_in(2))",
                   """theta*delta*Eneutr)*(y_out(2)-y_in(2))
         vindep(1)=vindep(1)-(phi(1,3)-theta*delta*Eaneutr)*(y_out(3)-y_in(3))""")
    return text


if __name__ == "__main__":
    src, out = map(Path, sys.argv[1:])
    out.mkdir(parents=True, exist_ok=True)
    (out / "nuclear90_module.f90").write_text(module(src))
    (out / "net90.f90").write_text(solver(src))
