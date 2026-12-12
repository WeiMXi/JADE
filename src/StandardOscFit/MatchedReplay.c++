#include "NativeModel.h++"
#include "DataPaths.h++"
#include "MatchedProvenance.h++"
#include "SolverNumerics.h++"
#include <iomanip>
#include <iostream>

int main(int argc, char** argv) try {
    stdosc::Options opt;
    std::string parameters;
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg{argv[i]};
        auto value = [&]() -> std::string {
            if (++i >= argc) throw std::runtime_error("Missing value for " + std::string(arg));
            return argv[i];
        };
        if (arg == "--help" || arg == "-h") {
            std::cout << "StandardOscMatchedReplay --parameters FILE (31 indexed coordinates)\n"
                      << stdosc::input_usage;
            return 0;
        }
        if (arg == "--parameters") parameters = value();
        else if (!stdosc::parse_input(opt,arg,value)) throw std::runtime_error("Unknown option: " + std::string(arg));
    }
    if (parameters.empty()) throw std::runtime_error("--parameters FILE is required");
    stdosc::require_inputs(opt);
    stdosc::matched::require_root_version();
    const auto x = stdosc::read_indexed_parameters(parameters,stdosc::Model::dimension());
    opt.verbose = false;
    opt.inner_tol = 1e-6;
    stdosc::Model m(opt);
    const double chi2 = m.evaluate(x.data());
    if (!m.stats.success) throw std::runtime_error(m.stats.message);
    // Keep the seven-column ledger on stdout; provenance goes to stderr.
    stdosc::matched::identity(std::clog);
    std::clog << "geo_shape=" << stdosc::geo_mode(opt) << '\n';
    std::clog << "mpi_runtime=not used (serial replay)\ndataset=207d\nordering=NO\ndyb_alpha=1\n"
                 "inner_tol=1e-6\ninner_maxiter=5000\nsource_width=.04\n";
    std::cout << std::setprecision(17) << chi2 << '\t' << m.stats.chi2_juno << '\t' << m.stats.chi2_tao_on << '\t'
              << m.stats.chi2_tao_off << '\t' << m.stats.chi2_dyb << '\t' << m.stats.prior << '\t' << m.stats.stationarity << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << "StandardOscMatchedReplay: " << e.what() << '\n';
    return 1;
}
