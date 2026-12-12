#pragma once
#include "DataPaths.h++"
#include "../common/SHA256.h++"
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <vector>

namespace stdosc {
// Whitened prompt-spectrum constraint: chi2 = || R q - d ||^2.
struct DayaBayConstraint {
    std::vector<double> R, d;
    std::size_t nq = 0, rank = 0;
    double chi2_reference = 0;
    [[nodiscard]] std::vector<double> residual(const std::vector<double>& q) const {
        if (q.size() != nq) throw std::invalid_argument("Daya Bay source dimension mismatch");
        std::vector<double> out(rank);
        for (std::size_t m = 0; m < rank; ++m) {
            const double* row = R.data() + m * nq;
            double value = -d[m];
            for (std::size_t k = 0; k < nq; ++k) value += row[k] * q[k];
            out[m] = value;
        }
        return out;
    }
    [[nodiscard]] double value(const std::vector<double>& q) const {
        double sum = 0;
        for (const double v : residual(q)) sum += v * v;
        return sum;
    }
    [[nodiscard]] double curvature(std::size_t k) const {
        double sum = 0;
        for (std::size_t m = 0; m < rank; ++m) {
            const double v = R[m * nq + k];
            sum += v * v;
        }
        return 2 * sum;
    }
};

inline constexpr char dyb_prompt_format[] = "DYB2025_TOTAL_PROMPT_V3";
inline constexpr char dyb_prompt_convention[] =
    "arXiv:2501.00746v2;Total;chol-whitened;true-reco-exact-overlap;Enu-1.806-12MeV-255;"
    "LO-IBD;fractions-U235-U238-Pu239-Pu241=0.564,0.076,0.304,0.056;units=1e-43cm2/MeV/fission";

inline DayaBayConstraint load_daya_bay_prompt(const std::string& path, std::size_t nq,
                                              const std::filesystem::path& flux_dir,
                                              const std::vector<double>& mixture) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open 2025 prompt operator: " + path);
    DayaBayConstraint out;
    std::string format, convention, basis_line, dimensions, token;
    if (!std::getline(in, format) || (format != dyb_prompt_format && format != "DYB2025_TOTAL_PROMPT_V2") ||
        !std::getline(in, convention) || convention != dyb_prompt_convention ||
        !std::getline(in, basis_line) || !std::getline(in, dimensions))
        throw std::runtime_error("Invalid 2025 prompt operator header: " + path);
    std::istringstream basis(basis_line), grid(dimensions);
    if (format == dyb_prompt_format) {
        for (double expected : mixture) {
            double value;
            if (!(basis >> value) || !std::isfinite(value) ||
                std::abs(value - expected) > 1e-12 * std::abs(expected))
                throw std::runtime_error("Daya Bay prompt operator uses a different source spectrum");
        }
    } else {
        for (const auto* isotope : isotopes) {
            const auto file = flux_path(flux_dir,isotope);
            if (!(basis >> token) || token.size() != 64 || token.find_first_not_of("0123456789abcdef") != std::string::npos)
                throw std::runtime_error("Invalid 2025 prompt flux SHA256 header: " + path);
            if (jade::cache::sha256_file(file) != token)
                throw std::runtime_error("2025 prompt source basis flux mismatch: " + file.string());
        }
    }
    if (basis >> token || !(grid >> out.rank >> out.nq) || grid >> token ||
        out.rank != 25 || out.nq != 255 || out.nq != nq)
        throw std::runtime_error("2025 prompt operator header/grid mismatch: " + path);
    out.d.resize(out.rank);
    out.R.resize(out.rank * out.nq);
    for (std::size_t m = 0; m < out.rank; ++m) {
        std::string line;
        if (!std::getline(in,line)) throw std::runtime_error("Missing 2025 prompt matrix row: " + path);
        std::istringstream row(line);
        auto read = [&](double& v) {
            if (!(row >> v) || !std::isfinite(v)) throw std::runtime_error("Invalid 2025 prompt matrix entry: " + path);
        };
        read(out.d[m]);
        for (std::size_t k = 0; k < out.nq; ++k) read(out.R[m * out.nq + k]);
        if (row >> token) throw std::runtime_error("Extra 2025 prompt matrix entry: " + path);
    }
    if (in >> token || !in.eof() || in.bad()) throw std::runtime_error("Invalid trailing 2025 prompt data: " + path);
    out.chi2_reference = out.value(std::vector<double>(nq, 1.));
    if (!std::isfinite(out.chi2_reference)) throw std::runtime_error("Nonfinite 2025 prompt reference chi2: " + path);
    return out;
}
} // namespace stdosc
