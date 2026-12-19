#pragma once

#include <cctype>
#include <sstream>
#include <string>

#include "util.hpp"

inline std::string lineName(std::string const& operation, bool const lobatto) {
    std::string name = operation;
    if (name.find('2') != std::string::npos) {
        return name + "Line";
    }
    name.front() = static_cast<char>(std::toupper(name.front()));
    return (lobatto ? "lobatto" : "legendre") + name + "Line";
}

inline std::string tensorBody(int const dimensions, int const order, int const width,
    std::string const& operation, bool const separate, std::string const& type) {
    bool const derivative = operation == "derivative";
    if (derivative && order == 1) {
        return {};
    }
    bool const face = operation == "trace" || operation == "lift";
    std::string const line = lineName(operation, width != order);

    std::ostringstream code;
    std::string pad = "    ";
    // Only a multi-axis Lobatto contraction exceeds the final output capacity.
    bool const scratch = separate && dimensions > 1 && width > order &&
        (derivative || operation == "analyze");
    if (scratch) {
        code << pad << "std::array<" << type << ", "
             << (order - int(derivative)) * ipow(width, dimensions - 1) << "> data;\n";
    }
    int pass = 0;
    auto const sweep = [&](int const from, int const to, int const blocks, int const stride,
                           std::string const& helper) {
        bool const first = pass == 0;
        ++pass;
        bool const last = face || pass == dimensions;
        char const* const work = scratch || !separate ? "data" : "output";
        // Expand backwards only when the output could overwrite unread input.
        if (blocks > 1) {
            code << pad << "#pragma GCC unroll 1\n";
            if (from < to && (face || !first || !separate)) {
                code << pad << "for (int block = " << blocks - 1 << "; block >= 0; --block) {\n";
            } else {
                code << pad << "for (int block = 0; block < " << blocks << "; ++block) {\n";
            }
            pad += "    ";
        }
        if (stride > 1) {
            code << pad << "#pragma GCC unroll 1\n"
                 << pad << "for (int j = 0; j < " << stride << "; ++j) {\n";
            pad += "    ";
        }
        auto const pointer = [&](char const* array, int const extent) {
            code << array << ".data()";
            if (blocks > 1) {
                code << " + block * " << extent * stride;
            }
            if (stride > 1) {
                code << " + j";
            }
        };
        code << pad << helper << '(';
        if (face) {
            code << "dg::face2sign(face), ";
        }
        pointer(first && separate ? "input" : work, from);
        code << ", ";
        pointer(last && separate ? "output" : work, to);
        code << ", " << stride << ");\n";
        for (int loops = int(blocks > 1) + int(stride > 1); loops > 0; --loops) {
            pad.resize(pad.size() - 4);
            code << pad << "}\n";
        }
    };

    // The prefix retains its input width, the suffix has its output width.
    // A previously differentiated axis is shorter in either region.
    auto const apply = [&](int const from, int const to, int const differentiated,
                           std::string const& helper) {
        for (int axis = dimensions - 1; axis >= 0; --axis) {
            if (axis == differentiated) {
                continue;
            }
            int blocks = ipow(from, axis);
            int stride = ipow(to, dimensions - 1 - axis);
            if (differentiated >= 0 && differentiated < axis) {
                blocks = blocks / from * (order - 1);
            }
            if (differentiated > axis) {
                stride = stride / to * (order - 1);
            }
            sweep(from, to, blocks, stride, helper);
        }
    };

    if (face || derivative) {
        code << pad << "switch (" << (face ? "dg::face2axis(face)" : "axis") << ") {\n";
        for (int axis = 0; axis < dimensions; ++axis) {
            pass = 0;
            if (axis + 1 == dimensions) {
                code << pad << "default:\n";
            } else {
                code << pad << "case " << axis << ":\n";
            }
            pad += "    ";
            int const blocks = ipow(width, axis);
            int const stride = ipow(width, dimensions - 1 - axis);
            if (derivative) {
                sweep(width, order - 1, blocks, stride, line);
                apply(width, order, axis, lineName("analyze", width != order));
            } else if (operation == "trace") {
                sweep(order, 1, blocks, stride, line);
            } else {
                sweep(1, order, blocks, stride, line);
            }
            code << pad << "break;\n";
            pad.resize(pad.size() - 4);
        }
        code << pad << "}\n";
    } else if (operation == "synthesize") {
        apply(order, width, -1, line);
    } else {
        apply(width, order, -1, line);
    }
    return code.str();
}
