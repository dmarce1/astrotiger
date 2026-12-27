"""Generate a single, fixed network using Microphysics' own input parsers."""

from pathlib import Path
import sys


def generate(micro, network, output):
    generator = micro / "networks/general_null"
    sys.path[:0] = [str(generator), str(micro / "util/build_scripts")]
    from write_network import write_network
    from write_probin import parse_param_file

    output.mkdir(parents=True, exist_ok=True)
    species = network / ("aprox13.net" if network.name == "aprox13" else "pynucastro.net")
    props = output / "network_properties.H"
    write_network(generator / "network_header.template", species, props, "")

    # These three isotope arrays are immutable. Use static CUDA constant
    # storage instead of managed allocations that require host registration.
    text = props.read_text()
    marker = "HIP_CONSTEXPR AMREX_GPU_MANAGED"
    if text.count(marker) != 3:
        raise ValueError("Unexpected Microphysics isotope array declarations")
    props.write_text(text.replace(marker, "HIP_CONSTEXPR AMREX_GPU_CONSTANT"))

    if network.name != "aprox13":
        # Upstream uses inline device arrays for the partition functions and
        # weak rates. A single CUDA translation unit needs internal linkage
        # without relocatable device code. Keep its tables private to the
        # kernel even when a CPU provider with the same names is linked.
        for name in ("partition_functions.H", "table_rates.H"):
            source = (network / name).read_text()
            (output / name).write_text(source.replace(
                "inline AMREX_GPU_DEVICE ", "static AMREX_GPU_DEVICE "))

    # AMReX Base headers only. No grid, parallel runtime or parameter parser.
    (output / "AMReX_Config.H").write_text(
        "#pragma once\n#define AMREX_SPACEDIM 3\n#define BL_SPACEDIM 3\n"
        "#define BL_NO_FORT\n#ifdef __CUDACC__\n"
        "#define AMREX_USE_GPU\n#define AMREX_USE_CUDA\n"
        "#define AMREX_GPU_MAX_THREADS 256\n#else\n"
        "#define AMREX_GPU_MAX_THREADS 0\n#endif\n")
    parameters = []
    for directory in [micro / "networks", network, micro / "integration",
                      micro / "integration/VODE", micro / "screening", micro / "neutrinos"]:
        if parse_param_file(parameters, directory / "_parameters"):
            raise ValueError(f"Invalid Microphysics parameters in {directory}")

    # Keep compile-time defaults so no process-wide mutable run parameters
    # or initialization of AMReX are needed. In particular use_tables=false
    # selects the analytic aprox13 rates.
    with (output / "extern_parameters.H").open("w") as header:
        print("#pragma once\n#include <AMReX_REAL.H>\n#include <AMReX_GpuQualifiers.H>\n",
              file=header)
        for param in parameters:
            if param.dtype == "string":  # diagnostic file names only
                continue
            value = param.default_format().removesuffix("_rt")
            if network.name == "ase-iron" and param.name == "atol_spec":
                # Resolve trace protons during Ni-56 electron capture. The
                # default 1e-8 mass-fraction error can dominate the net heat.
                value = "1.e-13"
            print(f"namespace {param.namespace}_rp {{ static AMREX_GPU_CONSTANT constexpr "
                  f"{param.get_cxx_decl()} {param.name} = {value}; }}", file=header)


if __name__ == "__main__":
    generate(*map(Path, sys.argv[1:]))
