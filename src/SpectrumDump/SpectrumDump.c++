// Dump JUNO / TAO reconstructed-energy spectra under the matched StandardOsc
// postfit conventions. Diagnostic tool only: it links the matched model and
// writes the binned predictions that `Model::evaluate` fills after its inner
// profile solve, i.e. the postfit spectra at the supplied outer vector.
//
// Run with a 31-coordinate fit vector for the selected NL model.
#include "NativeModel.h++"
#include "DataPaths.h++"
#include "MatchedProvenance.h++"
#include "SolverNumerics.h++"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
struct Args {
    std::filesystem::path output, parameters;
    stdosc::Options model;
    std::string tag = "standardosc_postfit";
};

Args parse(int argc, char** argv) {
    Args args;
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg{argv[i]};
        auto value = [&]() -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("missing value for " + std::string{arg});
            return argv[++i];
        };
        if (arg == "--output") args.output = value();
        else if (arg == "--parameters") args.parameters = value();
        else if (arg == "--tag") args.tag = value();
        else if (arg == "--dyb-prompt") args.model.dyb_prompt_file = value(); // Alias for --dyb-prompt-file.
        else if (stdosc::parse_input(args.model,arg,value)) continue;
        else if (arg == "-h" || arg == "--help") {
            std::cout << "StandardOscSpectrumDump --output PREFIX --parameters FILE (31 indexed coordinates) [--tag NAME]\n"
                      << stdosc::input_usage;
            std::exit(0);
        } else throw std::runtime_error("unknown option: " + std::string{arg});
    }
    if (args.output.empty()) throw std::runtime_error("--output is required");
    if (args.parameters.empty()) throw std::runtime_error("--parameters FILE is required");
    stdosc::require_inputs(args.model);
    args.model.verbose = false;
    args.model.inner_tol = 1e-6;
    return args;
}

void write_metadata(std::ostream& out, const stdosc::Options& options,
                    const stdosc::Model& model, const Args& args,
                    const std::vector<double>& x, double chi2) {
    out << "# tag=" << args.tag << " model=StandardOscMatched(MatchedNativeModel)"
        << " dataset=" << options.dataset << " ordering=" << options.ordering << '\n';
    out << "# chi2_total=" << std::setprecision(17) << chi2
        << " chi2_juno=" << model.stats.chi2_juno
        << " chi2_tao_on=" << model.stats.chi2_tao_on
        << " chi2_tao_off=" << model.stats.chi2_tao_off
        << " chi2_dyb=" << model.stats.chi2_dyb
        << " prior=" << model.stats.prior << '\n';
    out << "# dimension=" << x.size() << " alpha_index=" << stdosc::Model::alpha_index << '\n';
    out << "# geo_shape=" << stdosc::geo_mode(options) << '\n';
    out << "# reactor_normalization=fixed_near_and_far_rate_scales\n"
           "# ibd=leading_order\n";
    out << "# source_width=" << options.source_width
        << " source_parameterization=profiled_q_in_26_shared_segments"
        << " dyb_constraint=arXiv2501.00746v2_total_prompt dyb_alpha=fixed_1\n";
    out << "# inner_tol=" << options.inner_tol << " inner_maxiter=" << options.inner_maxiter << '\n';
}
} // namespace

int main(int argc, char** argv) try {
    const Args args = parse(argc, argv);
    const auto& options = args.model;
    stdosc::matched::require_root_version();
    const auto x = stdosc::read_indexed_parameters(args.parameters.string(),stdosc::Model::dimension());
    stdosc::Model model(options);
    const double chi2 = model.evaluate(x.data());
    if (!model.stats.success) throw std::runtime_error(model.stats.message);
    if (model.juno_prediction.empty() || model.tao_prediction.empty())
        throw std::runtime_error("model returned empty predictions");

    const auto write = [&](const std::filesystem::path& path, const std::string& detector,
                           const std::vector<double>& edges, const std::vector<double>& observed,
                           const std::vector<double>& signal, const std::vector<double>& background,
                           const std::vector<double>& prediction) {
        std::ofstream out(path);
        out.exceptions(std::ios::failbit | std::ios::badbit);
        write_metadata(out, options, model, args, x, chi2);
        out << "# detector=" << detector << " bins=" << prediction.size() << '\n';
        out << "# E_lo_MeV E_hi_MeV data signal total_background total_prediction residual\n";
        out << std::setprecision(10);
        for (std::size_t i = 0; i < prediction.size(); ++i) {
            // NativeModel stores the ROOT analysis grid already in MeV.
            const double lo = edges[i];
            const double hi = edges[i + 1];
            const double sig = signal.empty() ? 0.0 : signal[i];
            const double bkg = background.empty() ? 0.0 : background[i];
            out << lo << ' ' << hi << ' ' << observed[i] << ' ' << sig << ' ' << bkg << ' '
                << prediction[i] << ' ' << prediction[i] - observed[i] << '\n';
        }
        out.close();
    };

    const std::string prefix = args.output.string();
    write(prefix + "_standardosc_juno_spectra.tsv", "juno", model.edges, model.data,
          model.juno_signal, model.juno_background, model.juno_prediction);
    std::ofstream tao(prefix + "_standardosc_tao_spectra.tsv");
    tao.exceptions(std::ios::failbit | std::ios::badbit);
    write_metadata(tao, options, model, args, x, chi2);
    tao << "# detector=tao bins=" << model.tao_prediction.size()
        << "\n";
    tao << "# E_lo_MeV E_hi_MeV data total_prediction residual off_spectrum signal total_background\n";
    tao << std::setprecision(10);
    for (std::size_t i = 0; i < model.tao_prediction.size(); ++i) {
        tao << model.tao_edges[i] << ' ' << model.tao_edges[i + 1] << ' ' << model.tao_on[i] << ' '
            << model.tao_prediction[i] << ' ' << model.tao_prediction[i] - model.tao_on[i] << ' '
            << model.tao_off[i] << ' ' << model.tao_signal[i] << ' ' << model.tao_background[i] << '\n';
    }
    tao.close();
    std::cout << "Exported JUNO and TAO spectra, chi2=" << chi2 << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << "StandardOscSpectrumDump: " << error.what() << '\n';
    return 1;
}
