#pragma once
#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace stdosc {
struct Options {
    std::string dataset = "207d", ordering = "NO";
    std::string root, nl, leakage, flux_dir, model_config;
    std::string dyb_prompt_file, geo, low;
    double source_width = .04;
    int inner_maxiter = 5000;
    double inner_tol = 1e-4;
    bool verbose = true; // MPI driver enables informational messages only on rank zero.
};
struct Statistics {
    bool success = false;
    int inner_iterations = 0;
    double stationarity = 0, chi2_juno = 0, chi2_tao_on = 0, chi2_tao_off = 0;
    // Daya Bay term, kept out of `prior` and reported separately from the
    // JUNO/TAO components. Zero when the constraint is disabled.
    double chi2_dyb = 0;
    double prior = 0;
    std::size_t evaluations = 0, failures = 0;
    std::string message;
};
struct ProfileState {
    std::vector<double> q, off_background;
    bool have_profile = false;
};
// One model per worker/thread. ROOT input and NL state are owned by the PIMPL.
class Model {
public:
    explicit Model(const Options&);
    ~Model();
    Model(Model&&) noexcept;
    Model& operator=(Model&&) noexcept;
    Model(const Model&) = delete;
    Model& operator=(const Model&) = delete;
    double evaluate(const double* x); // Invalid/nonstationary profiles return 1e12; inspect stats.
    // Partial objective at a previously converged inner state; not a profile solve.
    // Preserves profile state and Statistics, including inner convergence flags.
    double fixed_inner_objective(const double* x, const ProfileState& state);
    std::size_t fixed_objective_calls = 0;
    ProfileState profile_state() const;
    void restore_profile(const ProfileState&);
    void reset_profile();
    std::vector<double> seed() const;
    double daya_bay_reference_chi2() const noexcept;
    static constexpr std::size_t alpha_index = 29;
    static constexpr std::size_t dimension() noexcept { return 31; }
    bool fixed(std::size_t i) const;
    std::pair<double,double> bounds(std::size_t i) const;
    std::vector<double> q, off_background;
    std::vector<double> edges, data, juno_prediction, juno_signal, juno_background;
    std::vector<double> tao_edges, tao_on, tao_off, tao_prediction, tao_signal, tao_background;
    Statistics stats;
private:
    double objective(const double* x, bool solve);
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
} // namespace stdosc
