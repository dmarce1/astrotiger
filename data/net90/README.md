# net90 data provenance

`net90_tables.inc` contains the isotope properties, reaction coefficients,
and electron and positron capture table from [net90 revision 1e5aa0fd](https://github.com/rmcabezon/net90/tree/1e5aa0fd64a1210a5d46eff4eb61721affc64012),
distributed under the enclosed [MIT license](LICENSE). OctoII compiles this C++
initializer once into the host rate table and uploads that table for CUDA burns.

The [C++ reaction and Jacobian expressions](../../src/nuclear/net90_rhs.inc)
retain the same ordering and free-nucleon capture corrections as OctoII's
original CUDA implementation. Both files are byte-identical to the C++
fragments generated for that solver from the pinned upstream release.

| C++ fragment | SHA-256 |
| --- | --- |
| `net90_tables.inc` | `6991e539647910fa61f4fcff0236bc297d99a2ca4f827e87df48cc1b12412414` |
| `net90_rhs.inc` | `18822d8b72a3b35f37665afd682112a4405c9aebe4d7d820da3b11580d6dc6d4` |
