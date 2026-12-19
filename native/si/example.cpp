// SPDX-License-Identifier: GPL-3.0-only
// Standalone demonstration with no board access. Either use frozen test
// sections or pipe in prepared numerical sections from an upstream extractor.
#include "channel.hpp"
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <string>

namespace {
using namespace pcbphys::si;

struct Input {
    Medium medium{50, 0, 0, 0, 0, 0, 0, 1, 0};
    Drive drive{5e9, 70, 1, 256};
    Variants groups;
};

Input example(const std::string& name) {
    Input a;
    if (name == "buried-6") {
        a.medium.modes = 2;
        a.drive = {2.5e9, 280, 1, 256};
        const double values[3][4] = {
            {2.909883919565335e-7, 2.8892718398261934e-7, 1.5186054739778306e-10, 1.5301058866903198e-10},
            {2.9097330125830844e-7, 2.889113356776764e-7, 1.518687096809841e-10, 1.53019276012344e-10},
            {2.90988395152228e-7, 2.8892718713142277e-7, 1.5186054573515845e-10, 1.530105870074821e-10}};
        for (unsigned i = 0; i < 3; ++i) {
            const auto& v = values[i];
            a.groups[i] = {{50, 0.24, 0.035, {v[0], v[1]}, {v[2], v[3]}, {v[2], v[3]}}};
        }
        return a;
    }
    const Line wide[] = {
        {15, 0.4, 0.035, {2.793266423899791e-7}, {1.2357976303777372e-10}, {1.0814968749430564e-10}},
        {15, 0.4, 0.035, {2.793067306460032e-7}, {1.2359388291117642e-10}, {1.0816643105420181e-10}},
        {15, 0.4, 0.035, {2.7944671887643286e-7}, {1.2356968912304124e-10}, {1.0815181493101373e-10}}};
    const Line narrow[] = {
        {20, 0.2, 0.035, {3.8341170500543235e-7}, {8.39483738448399e-11}, {7.05857973093301e-11}},
        {20, 0.2, 0.035, {3.833919151000003e-7}, {8.39555358591674e-11}, {7.059434343044533e-11}},
        {20, 0.2, 0.035, {3.835366393595715e-7}, {8.394340837066923e-11}, {7.058710492906495e-11}}};
    if (name == "step") {
        for (unsigned i = 0; i < 3; ++i) a.groups[i] = {wide[i], narrow[i], wide[i]};
    } else {
        a.medium = {50, 1.724e-8, 0.5, 0.015, 1e9, 1e5, 1e12, 1, 1};
        a.drive = {name == "closed" ? 1e10 : 5e9, 180, 1, 256};
        for (unsigned i = 0; i < 3; ++i) {
            a.groups[i] = {wide[i]};
            a.groups[i][0].length_mm = 100;
        }
    }
    return a;
}

Input read(std::istream& stream) {
    Input a;
    auto& m = a.medium;
    auto& d = a.drive;
    std::string format;
    int n = 0, modes = 0, faces = 0, density = 0;
    if (!(stream >> format >> n >> modes >> m.reference_ohm >> faces) ||
        format != "pcbphys.si.sections/1" || n < 1 || n > 128 || modes < 1 || modes > 2 ||
        faces < 0 || faces > 2)
        throw std::invalid_argument("Invalid section header");
    m.modes = static_cast<unsigned>(modes);
    m.faces = static_cast<unsigned>(faces);
    if (!(stream >> m.rho_ohm_m >> m.return_factor >> m.tan_delta >> m.reference_hz >>
          m.low_hz >> m.high_hz >> d.bitrate_bps >> d.rise_ps >> d.incident_v >> density) || density < 0)
        throw std::invalid_argument("Invalid material or excitation");
    d.min_samples_per_ui = static_cast<unsigned>(density);
    for (auto& group : a.groups) {
        group.resize(n);
        for (auto& line : group) {
            stream >> line.length_mm >> line.width_mm >> line.thickness_mm;
            for (unsigned j = 0; j < m.modes; ++j)
                stream >> line.l_h_m[j] >> line.c_f_m[j] >> line.csub_f_m[j];
            if (!stream) throw std::invalid_argument("Incomplete modal section");
        }
    }
    stream >> std::ws;
    if (!stream.eof()) throw std::invalid_argument("Trailing section data");
    return a;
}

void matrix(const Input& a) {
    validate_sections(a.medium, a.groups);
    const auto p = plan(a.drive);
    std::vector<double> f(p.bins + 1);
    for (unsigned k = 0; k <= p.bins; ++k) f[k] = k * p.spacing_hz;
    const auto net = network(a.medium, a.groups[0], f);
    const unsigned n = 2 * a.medium.modes;
    std::cout << "frequency_hz,out,in,real,imag\n";
    for (unsigned k = 0; k < net.size(); ++k)
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = 0; j < n; ++j) {
                const auto z = port(net[k], a.medium.modes, i, j);
                std::cout << f[k] << ',' << i << ',' << j << ',' << z.real() << ',' << z.imag() << '\n';
            }
}

void display(const Input& a, bool csv) {
    const auto output = eye(a.medium, a.groups, a.drive);
    const auto& r = output.result;
    if (csv) {
        const double dt = (1e12 / a.drive.bitrate_bps) / output.plan.samples_per_ui;
        std::cout << "relative_ps,receiver_v\n";
        for (std::size_t i = 0; i < output.period_v.size(); ++i)
            std::cout << i * dt << ',' << output.period_v[i] << '\n';
        return;
    }
    const double gap = r.min_high_v - r.max_low_v;
    std::cout << "scope=prepared_channel_only\nsamples=" << output.period_v.size()
              << "\nheight_v=" << std::max(0.0, gap) << "\nsigned_height_v=" << gap
              << "\nwidth_ui=" << r.right_ui - r.left_ui << "\nmissed_bits=" << r.missed_bits
              << "\nflight_ps=" << r.nominal_flight_ps << "\ndc_transmission=" << r.dc_transmission
              << "\nmax_singular_value=" << r.max_singular_value << '\n';
    for (std::size_t i = 0; i < output.sections.size(); ++i)
        std::cout << "z" << i << "_ohm=" << output.sections[i].nominal_ohm << '\n';
}
} // namespace

int main(int argc, char** argv) {
    const std::string name = argc >= 2 ? argv[1] : "";
    const std::string option = argc >= 3 ? argv[2] : "";
    if (argc > 3 || (name != "step" && name != "buried-6" && name != "lossy" &&
        name != "closed" && name != "stdin") ||
        (argc == 3 && option != "--csv" && option != "--matrix")) {
        std::cerr << "Usage: si_example step|buried-6|lossy|closed|stdin [--csv|--matrix]\n";
        return 2;
    }
    try {
        const Input a = name == "stdin" ? read(std::cin) : example(name);
        std::cout << std::setprecision(17);
        if (option == "--matrix") matrix(a);
        else display(a, option == "--csv");
        return std::cout.good() ? 0 : 1;
    } catch (const std::exception& e) {
        std::cerr << "si_example: " << e.what() << '\n';
        return 2;
    }
}
