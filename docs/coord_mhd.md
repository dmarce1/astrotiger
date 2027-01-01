# Magnetic flux on a mapped forest

`coord::magnetic::Topology` builds a CPU constrained-transport operator for
a fixed, regular three-dimensional forest. Each leaf is one control volume.
The caller provides compatible right-handed charts for the connectivity,
including periodic identifications, and Cartesian components of the fields.
The chart compatibility checks in `coord_forest_geometry` apply here too.

## Orientation and storage

* The forest emits each interior face tile once. Its flux is positive out
  of the owner. The peer uses its negative. A boundary tile has peer
  `magnetic::exterior`. A coarse side bordering fine leaves uses four fluxes.
* An edge can meet several roots. Follow signed tangent permutations through
  all incident root faces. The lexicographically first logical line fixes
  the positive direction. Endpoint indices lie on the exact dyadic root
  lattice. Splitting at all incident endpoints makes a coarse circulation
  include the same segments used by its neighbors, even on another face.
  Construction rejects incompatible handedness and self-reversing lines.
* Four oriented ranges per tile index a single array of edge integrals.
  A reversed range traverses from its first endpoint toward its last.
  The sorted endpoint workspace is temporary. The time update allocates
  nothing. Rebuild the topology whenever the leaf list changes.

The face integral uses the owner's outward area vector and mortar scale.
For an edge directed along logical coordinate \(q_i\), the integrand is
\(\mathbf{E}(x(q))\cdot\partial_i x\,dq_i\). Supply `advance` with the
**time integral** of this quantity per segment in simulation units. The
update and the cell balance computed by `balance` are

\[
  \Phi_f^{n+1}=\Phi_f^n-\sum_{e\subset\partial f} C_{fe}\,\mathcal E_e,
  \qquad V_c(\nabla\cdot B)_c=\sum_f D_{cf}\Phi_f.
\]

Each segment enters the oriented boundary of a cell twice with opposing
signs, so \(DC=0\). This is the integral CT construction of
[Evans and Hawley (1988)](https://adsabs.harvard.edu/pdf/1988ApJ...332..659E).
[Olivares et al. (2019), pp. 8–10](https://discovery.ucl.ac.uk/id/eprint/10090446/1/aa35559-19.pdf#page=8)
discuss restriction of magnetic fluxes and electric line integrals at
refinement interfaces. The common segment representation here supplies
a single circulation on a synchronized mesh. The existing Cartesian
Raviart–Thomas operator stores polynomial traces and remains unchanged.

## Validation and scope

`Coord.MHD` uses a Cartesian core and six curved wedges with conforming
and 2:1 rotated and reflected seams, plus a periodic cylindrical annulus.
It excites each edge independently to check every column of \(DC\) in
exactly representable arithmetic. A separate surface quadrature on each
whole leaf side compares the accumulated tile fluxes for a uniform field,
the curl \((x+y,z-y,x)\) of a quadratic potential, and a Faraday step with
that potential as a prescribed electric field. The test reports maximum
absolute divergence and the volume-weighted mean of absolute divergence.
It also reverses individual edge incidences and rejects an inconsistent
seam orientation.

The focused GCC 15.2 binary64 checks with strict floating point yielded the
same diagnostics in Release and Debug with ASan and UBSan. All 910 single
edge tests had exactly zero balance. The following rounded upper bounds cover the
three physical-field checks on each mesh.

| Mesh | Leaves | Face tiles | Edge segments | Max absolute divergence | Max volume-weighted mean |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ball | 56 | 180 | 202 | 5.12e-15 | 1.48e-15 |
| Refined ball | 168 | 576 | 666 | 1.57e-14 | 1.97e-15 |
| Annulus | 8 | 32 | 42 | 1.94e-15 | 1.10e-15 |

This operator has no production MHD dispatch. It does not reconstruct
electric fields, evolve fluid variables or energy, prolong a field during
regridding, synchronize subcycles, or establish GLM, HPX or accelerator
coverage. No wave, shock or performance claims follow from these tests.
