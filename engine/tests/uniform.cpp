// Uniform layers: with no pattern, RCWA must give the thin-film result exactly. The reference is
// BerremanCalculator's 4x4 engine.
//
//   uniform write <dir>   writes each case as a Berreman stack file, <dir>/<case>.berr
//   uniform check <dir>   compares with <dir>/<case>.csv, from: berreman evaluate <case>.berr --csv <case>.csv
//   uniform show <dir>    prints RCWA and Berreman side by side (closed form)
//
// Each case is solved five ways: the closed form for uniform layers, and the general eigenvector
// path with only the zero order, with orders -3..3, with orders -3..3 at conical incidence
// (phi = 35 degrees; a uniform stack does not care), and as a 2D stack with orders -2..2 in x and
// in y, conical. All five must agree with Berreman.
#include "rcwa/rcwa.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

struct Film {
    double n, k, d;  // nm
};

struct Case {
    std::string name;
    double wavelength;  // nm
    double n_inc;
    std::vector<Film> films;
    double n_exit, k_exit;
    double angle_from, angle_to, angle_step;
};

std::vector<Case> cases() {
    std::vector<Case> c;
    c.push_back({"ar_mgf2", 550, 1.0, {{1.38, 0, 99.64}}, 1.52, 0, 0, 85, 5});
    c.push_back({"absorbing", 633, 1.0, {{2.4, 0.01, 120}, {1.46, 0, 200}, {0.056, 4.28, 30}}, 1.5, 0, 0, 85, 5});
    c.push_back({"tir", 600, 1.5, {{1.38, 0, 100}}, 1.0, 0, 0, 85, 5});
    std::vector<Film> qw;
    for (int i = 0; i < 10; ++i) {
        qw.push_back({2.35, 0, 58.5});
        qw.push_back({1.46, 0, 94.2});
    }
    c.push_back({"quarter_wave", 600, 1.0, qw, 1.52, 0, 0, 85, 5});
    c.push_back({"thick_metal", 633, 1.0, {{0.18, 3.0, 200}}, 1.5, 0, 0, 85, 5});
    c.push_back({"thick_silicon", 800, 1.0, {{3.7, 0.006, 2000}}, 1.45, 0, 0, 85, 5});
    return c;
}

void write_berr(const Case& c, const std::string& path) {
    std::ofstream f(path);
    f.precision(17);
    f << "{ \"format\": \"berreman-stack\", \"version\": 1, \"title\": \"" << c.name << "\",\n";
    f << "  \"source\": \"MetasurfaceRCWA engine/tests/uniform.cpp\",\n";
    f << "  \"units\": { \"length\": \"nm\", \"spectral\": \"nm\" },\n  \"materials\": {\n";
    f << "    \"inc\": { \"n\": " << c.n_inc << " },\n";
    f << "    \"exit\": { \"n\": [" << c.n_exit << ", " << c.k_exit << "] }";
    for (size_t i = 0; i < c.films.size(); ++i)
        f << ",\n    \"f" << i << "\": { \"n\": [" << c.films[i].n << ", " << c.films[i].k << "] }";
    f << "\n  },\n  \"incident\": { \"material\": \"inc\" },\n  \"layers\": [";
    for (size_t i = 0; i < c.films.size(); ++i)
        f << (i ? ", " : " ") << "{ \"material\": \"f" << i << "\", \"thickness\": " << c.films[i].d << " }";
    f << " ],\n  \"exit\": { \"material\": \"exit\" },\n";
    f << "  \"sweep\": { \"spectral\": " << c.wavelength << ", \"angle_deg\": { \"from\": " << c.angle_from
      << ", \"to\": " << c.angle_to << ", \"step\": " << c.angle_step << " } } }\n";
}

struct Row {
    double angle, Rp, Tp, Rs, Ts;
};

std::vector<Row> read_csv(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot read " + path);
    std::string line;
    std::getline(f, line);
    std::map<std::string, int> col;
    {
        std::stringstream ss(line);
        std::string h;
        for (int i = 0; std::getline(ss, h, ','); ++i) col[h] = i;
    }
    for (const char* need : {"angle_deg", "R_p", "T_p", "R_s", "T_s"})
        if (!col.count(need)) throw std::runtime_error(path + ": no column " + need);
    std::vector<Row> rows;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::vector<std::string> v;
        std::stringstream ss(line);
        std::string x;
        while (std::getline(ss, x, ',')) v.push_back(x);
        auto at = [&](const char* k) { return std::stod(v.at(col[k])); };
        rows.push_back({at("angle_deg"), at("R_p"), at("T_p"), at("R_s"), at("T_s")});
    }
    return rows;
}

rcwa::Stack stack_of(const Case& c) {
    rcwa::Stack s;
    s.period = 0.8 * c.wavelength;  // matters only when orders other than zero are kept
    s.eps_incident = rcwa::eps_from_nk(c.n_inc);
    s.eps_exit = rcwa::eps_from_nk(c.n_exit, c.k_exit);
    for (const Film& f : c.films) s.layers.push_back({f.d, rcwa::eps_from_nk(f.n, f.k), {}});
    return s;
}

struct Way {
    const char* name;
    int max_order;
    bool eigen;
    double phi;
    double period_y = 0;  // in wavelengths; nonzero: solved as a 2D stack, orders in x and y
};

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: uniform write|check <dir>\n";
        return 2;
    }
    const std::string cmd = argv[1], dir = argv[2];
    if (cmd == "write") {
        for (const Case& c : cases()) write_berr(c, dir + "/" + c.name + ".berr");
        return 0;
    }
    if (cmd == "show" && argc == 3) {
        for (const Case& c : cases()) {
            const auto rows = read_csv(dir + "/" + c.name + ".csv");
            const rcwa::Stack st = stack_of(c);
            for (const Row& row : rows) {
                const rcwa::Result s = rcwa::solve(st, {c.wavelength, row.angle, 0, 1.0, 0.0}, {});
                const rcwa::Result p = rcwa::solve(st, {c.wavelength, row.angle, 0, 0.0, 1.0}, {});
                std::printf("%-14s %4.1f  Rs %.6f %.6f  Ts %.6f %.6f  Rp %.6f %.6f  Tp %.6f %.6f\n", c.name.c_str(),
                            row.angle, s.R, row.Rs, s.T, row.Ts, p.R, row.Rp, p.T, row.Tp);
            }
        }
        return 0;
    }
    if (cmd != "check") return 2;

    const Way ways[] = {{"closed form", 0, false, 0},
                        {"eigen, order 0", 0, true, 0},
                        {"eigen, orders -3..3", 3, true, 0},
                        {"eigen, orders -3..3, phi 35", 3, true, 35},
                        {"2D, orders -2..2 by -2..2, phi 35", 2, true, 35, 0.7}};
    const double tol = 1e-9;
    int failures = 0;
    for (const Case& c : cases()) {
        const auto rows = read_csv(dir + "/" + c.name + ".csv");
        for (const Way& w : ways) {
            rcwa::Stack st = stack_of(c);
            st.period_y = w.period_y * c.wavelength;
            double worst = 0, worst_angle = 0;
            for (const Row& row : rows) {
                rcwa::Options o{w.max_order, w.eigen};
                const rcwa::Result s = rcwa::solve(st, {c.wavelength, row.angle, w.phi, 1.0, 0.0}, o);
                const rcwa::Result p = rcwa::solve(st, {c.wavelength, row.angle, w.phi, 0.0, 1.0}, o);
                for (double e : {s.R - row.Rs, s.T - row.Ts, p.R - row.Rp, p.T - row.Tp})
                    if (!(std::abs(e) <= worst)) {
                        worst = std::isnan(e) ? INFINITY : std::abs(e);
                        worst_angle = row.angle;
                    }
            }
            const bool ok = worst <= tol;
            failures += !ok;
            std::printf("%-14s %-34s worst |dR|,|dT| %.2e at %4.1f deg  %s\n", c.name.c_str(), w.name, worst,
                        worst_angle, ok ? "ok" : "FAIL");
        }
    }
    std::printf("%s\n", failures ? "FAILED" : "all agree with Berreman to 1e-9");
    return failures ? 1 : 0;
}
