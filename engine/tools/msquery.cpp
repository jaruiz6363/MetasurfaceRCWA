// msquery — answers lookups in a metasurface library through metasurface.hpp, one per line of
// standard input, so that a port of it to another language (examples/optiland) can be checked
// value by value. Each line is a query, each answer one line of numbers (%.17g):
//
//   jones <library> <wavelength> <q> <theta> <phi>              t_ss t_sp t_ps t_pp (re im each), or "none"
//   zone <library> <design> <wavelength> <theta> <phi> [channel] the zone average's Jones matrix, or "none"
//   choice <library> <design> [channel]                         the atom of every phase bin, its parameters in turn
//   pair <library> <w1> <channel1> <w2> <channel2>              the choice for two targets: the atom of every pair of bins
//   pairzone <library> <w1> <channel1> <w2> <channel2> <k> <wavelength> <theta> <phi>
//                                                               its design order for target k (1 or 2), or "none"
//   targets <library> <bins> <w1:channel1,w2:channel2,...>      the choice for any number of targets, bins steps each
//   targetzone <library> <bins> <w1:channel1,...> <k> <wavelength> <theta> <phi>
//                                                               its design order for target k (1 to K), or "none"
//   media <library> <wavelength>                                n_incident n_exit
//   feature <atom> <period> <lattice> <q>                       the atom's smallest feature (lattice: square or
//                                                               hexagonal; no library needed)
//
// msquery feature=<nm> makes every choice (choice, zone, pair, targets, ...) search only atoms
// whose smallest feature is at least that many nm (metasurface.hpp, smallest_feature).
//
// q is the atom's parameters, comma separated (a post's radius alone). The channel is as
// metasurface.hpp's parse_channel reads it, y>y by default. Lengths in nm, angles in degrees; a
// library's path may not hold spaces. For a supercell library q is 1 / N, and the Jones matrix is
// in the grating-fixed basis load() puts it in.
#include "metasurface/metasurface.hpp"

#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

void print_jones(const ms::Jones& j) {
    for (size_t k = 0; k < 4; ++k) std::printf("%s%.17g %.17g", k ? " " : "", j[k].real(), j[k].imag());
    std::printf("\n");
}

std::vector<double> parameters(const std::string& s) {
    std::vector<double> q;
    std::stringstream in(s);
    std::string item;
    while (std::getline(in, item, ',')) q.push_back(std::stod(item));
    return q;
}

}  // namespace

int main(int argc, char** argv) {
    double feature = 0;
    for (int a = 1; a < argc; ++a) {
        const std::string arg = argv[a];
        if (arg.rfind("feature=", 0) == 0) {
            feature = std::stod(arg.substr(8));
        } else {
            std::fprintf(stderr, "usage: msquery [feature=<nm>] < queries\n");
            return 1;
        }
    }
    ms::Cache cache;
    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream in(line);
        std::string what, path;
        if (!(in >> what >> path)) continue;
        if (what == "feature") {   // path is the atom
            double period;
            std::string lattice, q;
            in >> period >> lattice >> q;
            std::printf("%.17g\n", ms::smallest_feature(path, parameters(q), period, lattice == "hexagonal"));
            std::fflush(stdout);
            continue;
        }
        const auto lib = cache.library(path);
        if (!lib->error.empty()) {
            std::fprintf(stderr, "%s\n", lib->error.c_str());
            return 1;
        }
        const auto channel = [&](ms::Channel* ch) {
            std::string name;
            if ((in >> name) && !ms::parse_channel(name, ch)) {
                std::fprintf(stderr, "not a channel: %s\n", name.c_str());
                return false;
            }
            return true;
        };
        if (what == "jones") {
            double w, t, p;
            std::string q;
            in >> w >> q >> t >> p;
            ms::Jones j;
            if (ms::jones(*lib, w, parameters(q), t, p, &j)) print_jones(j);
            else std::printf("none\n");
        } else if (what == "zone") {
            double design, w, t, p;
            in >> design >> w >> t >> p;
            ms::Channel ch;
            if (!channel(&ch)) return 1;
            const auto zones = cache.zones(lib, design, ch, feature);
            ms::Jones j;
            if (zones->error.empty() && ms::jones(*zones, w, 0.0, t, p, &j)) print_jones(j);
            else std::printf("none\n");
        } else if (what == "choice") {
            double design;
            in >> design;
            ms::Channel ch;
            if (!channel(&ch)) return 1;
            const auto c = cache.choice(lib, design, ch, feature);
            bool first = true;
            for (const auto& q : c->atoms)
                for (double x : q) {
                    std::printf("%s%.17g", first ? "" : " ", x);
                    first = false;
                }
            std::printf("\n");
        } else if (what == "pair" || what == "pairzone") {
            ms::Target t1, t2;
            in >> t1.wavelength_nm;
            if (!channel(&t1.channel)) return 1;
            in >> t2.wavelength_nm;
            if (!channel(&t2.channel)) return 1;
            if (what == "pair") {
                const auto c = cache.pair_choice(lib, t1, t2, feature);
                bool first = true;
                for (const auto& q : c->atoms)
                    for (double x : q) {
                        std::printf("%s%.17g", first ? "" : " ", x);
                        first = false;
                    }
                std::printf("\n");
            } else {
                int k;
                double w, t, p;
                in >> k >> w >> t >> p;
                const auto zones = cache.pair_zones(lib, t1, t2, k, feature);
                ms::Jones j;
                if (zones->error.empty() && ms::jones(*zones, w, 0.0, t, p, &j)) print_jones(j);
                else std::printf("none\n");
            }
        } else if (what == "targets" || what == "targetzone") {
            int bins;
            std::string list;
            in >> bins >> list;
            std::vector<ms::Target> targets;
            std::stringstream items(list);
            std::string item;
            while (std::getline(items, item, ',')) {
                const auto colon = item.find(':');
                ms::Target t;
                t.wavelength_nm = std::stod(item.substr(0, colon));
                if (colon != std::string::npos && !ms::parse_channel(item.substr(colon + 1), &t.channel)) {
                    std::fprintf(stderr, "not a channel: %s\n", item.c_str());
                    return 1;
                }
                targets.push_back(t);
            }
            if (what == "targets") {
                const auto c = cache.targets_choice(lib, targets, bins, feature);
                bool first = true;
                for (const auto& q : c->atoms)
                    for (double x : q) {
                        std::printf("%s%.17g", first ? "" : " ", x);
                        first = false;
                    }
                std::printf("\n");
            } else {
                int k;
                double w, t, p;
                in >> k >> w >> t >> p;
                const auto zones = cache.targets_zones(lib, targets, bins, k, feature);
                ms::Jones j;
                if (zones->error.empty() && ms::jones(*zones, w, 0.0, t, p, &j)) print_jones(j);
                else std::printf("none\n");
            }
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
