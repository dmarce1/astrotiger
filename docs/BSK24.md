# BSk24 cold neutron-star data

The coefficients in [bsk24_data](../data/bsk24/bsk24_segments.cpp) come from the zero-temperature,
beta-equilibrated [CompOSE PCP(BSK24) table 253](https://compose.obspm.fr/eos/253).
The underlying model is described by [Goriely, Chamel & Pearson (2013)](https://doi.org/10.1103/PhysRevC.88.024308)
and [Pearson et al. (2018)](https://doi.org/10.1093/mnras/sty2413).
See the [CompOSE data sheet](https://compose.obspm.fr/download/1D/NS/Skyrme/BSK24/eos.pdf)
and the archive README for the crust updates and full references.

The `bsk24_data` library stores all four columns as hexadecimal binary64 literals. To regenerate them,
download [eos.zip](https://compose.obspm.fr/download/1D/NS/Skyrme/BSK24/eos.zip)
and run `python3 tools/bsk24/import.py /path/to/eos.zip`. The importer
checks SHA-256 digests of the two input files before writing. It uses
`eos.nb` for baryon number density $n$ and the fourth column of `eos.thermo`
for $q=P/n$. At the first knot the total energy per baryon is
$m_n(1+Q_7)$ using the neutron mass in the header and column ten.

## Representation

We interpolate pressure as a power law on each interval, following the
[piecewise-polytrope formulation in AthenaK](https://ias-astrophysics.github.io/athenak-docs/dyngrmhd_eos.html).
The table stores rest density $\rho_i$, $r_i=P_i/\rho_i$, specific
internal energy $\epsilon_i$ and slope $a_i=d\log r/d\log\rho$.
For $\rho_i\leq\rho<\rho_{i+1}$ we use

$$
r=r_i(\rho/\rho_i)^{a_i},\qquad
P_c=\rho r,\qquad
\epsilon_c=\epsilon_i+(r-r_i)/a_i,\qquad
P_c'=(1+a_i)r .
$$

This integrates the cold first law $d\epsilon_c=P_c\,d\rho/\rho^2$
exactly within each segment. Energy is continuous across the joins and can
differ slightly from the separately tabulated energy. To extend to vacuum,
we continue the first segment below the table, imposing $h(0)=1$ and
matching total energy at the first knot. This fixes the rest-mass convention
$\rho=m_b n$ with $m_b c^2=930.4083866676964$ MeV. Baryon masses quoted
using other conventions scale in proportion to the chosen $m_b$.

The code uses $G=c=M_\odot=1$. One MeV/fm³ corresponds to
$2.886514623283292\times10^{-6}$ in these units. One length unit is
1.47662503805 km. The generator uses the nominal solar mass parameter
$GM_\odot=1.3271244\times10^{20}$ m³/s².

We retain 414 of the 454 knots (13,248 bytes of doubles), through
$n=1.0957734$ fm⁻³ or $\rho=0.0029428500400229721$. Both endpoints of
every retained segment satisfy $0<P_c'/h_c\leq1$, where
$h_c=1+\epsilon_c+P_c/\rho$. The sound speed varies monotonically within a
segment. The next segment violates causality. Higher densities are rejected.
The last knot supplies the left derivative. Other knots use right derivatives.
