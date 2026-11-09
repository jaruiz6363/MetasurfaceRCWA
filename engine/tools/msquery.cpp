// msquery — answers lookups in a metasurface library through metasurface.hpp, one per line of
// standard input, so that a port of it to another language (examples/optiland) can be checked
// value by value. Each line is a query, each answer one line of numbers (%.17g):
//
//   jones <library> <wavelength> <radius> <theta> <phi>   t_ss t_sp t_ps t_pp (re im each), or "none"
//   zone <library> <design> <wavelength> <theta> <phi>    the zone average's Jones matrix, or "none"
//   choice <library> <design>                             the post radius of every phase bin
//   media <library> <wavelength>                          n_incident n_exit
//
// Lengths in nm, angles in degrees; a library's path may not hold spaces. For a supercell library
// "radius" is 1 / N, and the Jones matrix is in the grating-fixed basis load() puts it in.
#include "metasurface/metasurface.hpp"

#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>

namespace {

void print_jones(const ms::Jones& j) {
    for (size_t k = 0; k < 4; ++k) std::printf("%s%.17g %.17g", k ? " " : "", j[k].real(), j[k].imag());
    std::printf("\n");
}

}  // namespace

int main() {
    ms::Cache cache;
    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream in(line);
        std::string what, path;
        if (!(in >> what >> path)) continue;
        const auto lib = cache.library(path);
        if (!lib->error.empty()) {
            std::fprintf(stderr, "%s\n", lib->error.c_str());
            return 1;
        }
        if (what == "jones") {
            double w, r, t, p;
            in >> w >> r >> t >> p;
            ms::Jones j;
            if (ms::jones(*lib, w, r, t, p, &j)) print_jones(j);
            else std::printf("none\n");
        } else if (what == "zone") {
            double design, w, t, p;
            in >> design >> w >> t >> p;
            const auto zones = cache.zones(lib, design);
            ms::Jones j;
            if (zones->error.empty() && ms::jones(*zones, w, 0.0, t, p, &j)) print_jones(j);
            else std::printf("none\n");
        } else if (what == "choice") {
            double design;
            in >> design;
            const auto c = cache.choice(lib, design);
            for (size_t b = 0; b < c->radius.size(); ++b) std::printf("%s%.17g", b ? " " : "", c->radius[b]);
            std::printf("\n");
        } else if (what == "media") {
            double w, ni, ne;
            in >> w;
            ms::media(*lib, w, &ni, &ne);
            std::printf("%.17g %.17g\n", ni, ne);
        } else {
            std::fprintf(stderr, "unknown query: %s\n", what.c_str());
            return 1;
        }
        std::fflush(stdout);
    }
    return 0;
}
