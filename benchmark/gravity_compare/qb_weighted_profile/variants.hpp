#pragma once

#include <cstdio>
#include <stdexcept>
#include <string_view>

#include "../qb_fmg_profile/trial.hpp"

namespace trial {

// One driver per process. Set these before construction and never mutate
// them while HPX worker tasks are using the solver.
struct Options {
    double pre = 1.15, post = 1.15, intermediate = 1.15;
    double finest = 1., next = 1., tolerance = 1.e-11;
    int taper = 32, check = 0;
    bool quadratic = false, extra = false, fewerPre = false, fewerPost = false;
};

inline Options opt;

inline void select(std::string_view method, bool periodic) {
    opt = {};
    if (periodic)
        opt.finest = 1.1;
    if (method == "seed") opt.quadratic = true;
    if (method == "extra") opt.extra = true;
    if (method == "tail") opt.taper = 2;
    if (method == "short") opt.taper = 1;
    if (method == "v12") opt.fewerPre = true;
    if (method == "v21") opt.fewerPost = true;
    if (method == "late") opt.check = periodic ? 6 : 7;
    if (method == "r7") opt.tolerance = 1.e-7;
    if (method == "r5") opt.tolerance = 1.e-5;
    if (method.starts_with("w")) {
        // Fine pre and post weights, coarse relaxation, finest and
        // next restriction multipliers, then the taper depth.
        int a, b, c, d, e, f;
        if (std::sscanf(method.data(), "w%d-%d-%d-%d-%d-%d", &a, &b, &c, &d, &e, &f) != 6)
            throw std::invalid_argument("Malformed MG screen");
        opt.pre = a / 100.;
        opt.post = b / 100.;
        opt.intermediate = c / 100.;
        opt.finest = d / 100.;
        opt.next = e / 100.;
        opt.taper = f;
    }
}
}    // namespace trial
