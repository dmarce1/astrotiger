#include <exception>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include <hpx/hpx_init.hpp>
#include <hpx/modules/program_options.hpp>

#include "dwd.hpp"
#include "hpx_worker_traps.hpp"

static double readOptions(int n, char **args) {
    namespace po = hpx::program_options;
    octoII::OptionParsingEnvironment const parsing;
    po::options_description flags("Mehta Double_Det");
    std::string problem, path;
    double end = 120;
    flags.add_options()
        ("run.configFile", po::value(&path), "OctoII DWD input")
        ("run.problem", po::value(&problem), "dwd_merger")
        ("run.finalTime", po::value(&end), "physical end time in s");
    dwd::addOptions(flags);
    po::variables_map values;
    po::store(po::parse_command_line(n, args, flags,
        po::command_line_style::default_style & ~po::command_line_style::allow_guessing), values);
    if (values.count("run.configFile")) {
        std::ifstream in(values["run.configFile"].as<std::string>());
        if (!in) throw std::invalid_argument("Cannot read DWD configuration");
        po::store(po::parse_config_file(in, flags), values);
    }
    po::notify(values);
    if (problem != "dwd_merger")
        throw std::invalid_argument("Select --run.problem=dwd_merger or supply --run.configFile");
    return end;
}

int main(int argc, char **argv) {
    octoII::registerWorkerTraps();
    hpx::init_params params;
    params.cfg = {"hpx.commandline.allow_unknown=1", "hpx.stacks.small_size=2097152"};
    return hpx::init([](int n, char **args) {
        int status = 0;
        try {
            double const end = readOptions(n, args);
            dwd::evolve(dwd::input, end);
        } catch (std::exception const &e) {
            std::cerr << "dwd_merger: " << e.what() << '\n';
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
