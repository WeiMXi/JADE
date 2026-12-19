#include "TAOChiSquare2026.h++"

#include "jade_paths.h++"

#include <TDecompChol.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TParameter.h>
#include <TMatrixD.h>
#include <TGraph.h>
#include <TObjString.h>
#include <nlohmann/json.hpp>
#include <cmath>

#include <algorithm>
#include <iterator>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace jade::juno {

namespace {

template <typename TObjectType>
auto require_object(TDirectory& directory, const char* name) -> TObjectType* {
    TObjectType* object = nullptr;
    directory.GetObject(name, object);
    if (object == nullptr) {
        throw std::runtime_error(std::string{"missing TAO object: "} + name);
    }
    return object;
}

[[nodiscard]] auto matrix_from_histogram(const TH2& histogram) -> TAOResponseMatrix2026 {
    auto result = TAOResponseMatrix2026{};
    result.input_bins = histogram.GetNbinsX();
    result.output_bins = histogram.GetNbinsY();
    result.input_edges_mev.reserve(static_cast<std::size_t>(result.input_bins) + 1U);
    result.output_edges_mev.reserve(static_cast<std::size_t>(result.output_bins) + 1U);
    for (int i = 1; i <= result.input_bins; ++i) {
        if (i == 1) {
            result.input_edges_mev.push_back(histogram.GetXaxis()->GetBinLowEdge(i));
        }
        result.input_edges_mev.push_back(histogram.GetXaxis()->GetBinUpEdge(i));
    }
    for (int i = 1; i <= result.output_bins; ++i) {
        if (i == 1) {
            result.output_edges_mev.push_back(histogram.GetYaxis()->GetBinLowEdge(i));
        }
        result.output_edges_mev.push_back(histogram.GetYaxis()->GetBinUpEdge(i));
    }
    result.values.resize(static_cast<std::size_t>(result.input_bins)
                       * static_cast<std::size_t>(result.output_bins));
    for (int ix = 0; ix < result.input_bins; ++ix) {
        for (int iy = 0; iy < result.output_bins; ++iy) {
            result.values[static_cast<std::size_t>(ix) * static_cast<std::size_t>(result.output_bins)
                        + static_cast<std::size_t>(iy)] = histogram.GetBinContent(ix + 1, iy + 1);
        }
    }
    return result;
}

[[nodiscard]] auto total(const std::vector<double>& values) -> double {
    return std::accumulate(values.begin(), values.end(), 0.0);
}

void validate_axis(const TAxis& axis) {
    for (int i = 1; i <= axis.GetNbins(); ++i) {
        const double low = axis.GetBinLowEdge(i);
        const double high = axis.GetBinUpEdge(i);
        if (!std::isfinite(low) || !std::isfinite(high) || high <= low) {
            throw std::runtime_error("invalid weighted TAO leakage axis");
        }
    }
}

void require_same_axis(const TAxis& left, const TAxis& right) {
    validate_axis(left);
    validate_axis(right);
    if (left.GetNbins() != right.GetNbins()) {
        throw std::runtime_error("weighted TAO leakage axis dimensions differ");
    }
    for (int i = 1; i <= left.GetNbins() + 1; ++i) {
        if (std::abs(left.GetBinLowEdge(i) - right.GetBinLowEdge(i)) > 1.0e-12) {
            throw std::runtime_error("weighted TAO leakage axis edges differ");
        }
    }
}

struct LeakageContract {
    const char* w;
    const char* u;
    const char* d;
    const char* d2;
};

[[nodiscard]] auto leakage_contract(TFile& file, TAOLeakageDiagnostics2026& diagnostics)
    -> LeakageContract {
    const auto* manifest_object = require_object<TObjString>(file, "Metadata/manifest");
    // ROOT already exports nlohmann's parser. Reject duplicate JSON keys rather
    // than letting last-key-wins silently change a schema or denominator.
    auto object_keys = std::vector<std::vector<std::string>>{};
    const auto manifest = nlohmann::json::parse(manifest_object->GetString().Data(),
        [&](int, nlohmann::json::parse_event_t event, nlohmann::json& value) {
            if (event == nlohmann::json::parse_event_t::object_start) {
                object_keys.emplace_back();
            } else if (event == nlohmann::json::parse_event_t::key) {
                const auto key = value.get<std::string>();
                auto& keys = object_keys.back();
                if (std::find(keys.begin(), keys.end(), key) != keys.end()) {
                    throw std::runtime_error("duplicate TAO leakage manifest key: " + key);
                }
                keys.push_back(key);
            } else if (event == nlohmann::json::parse_event_t::object_end) {
                object_keys.pop_back();
            }
            return true;
        });
    if (!manifest.is_object()) throw std::runtime_error("TAO leakage manifest must be a JSON object");
    auto exact_string = [](const nlohmann::json& object, const char* key, const char* expected) {
        const auto entry = object.find(key);
        if (entry == object.end() || !entry->is_string() || entry->get<std::string>() != expected) {
            throw std::runtime_error(std::string{"unknown/conflicting TAO leakage contract: "} + key);
        }
    };
    if (manifest.contains("schema")) {
        exact_string(manifest, "schema", "tao-coincidence-matrices-v1");
        if (manifest.contains("schema_version")) {
            throw std::runtime_error("conflicting TAO leakage schema identities");
        }
        const auto production = manifest.find("production_matrices");
        if (production == manifest.end() || !production->is_boolean() || !production->get<bool>()) {
            throw std::runtime_error("Selected TAO leakage lacks production_matrices=true");
        }
        bool contract_found = false;
        if (manifest.contains("matrix_contract")) {
            exact_string(manifest, "matrix_contract",
                "Selected=PassAll; X/Y flows retained; selected row denominator=sum selected W including all Y flows");
            contract_found = true;
        }
        if (manifest.contains("merge")) {
            const auto& merge = manifest.at("merge");
            if (!merge.is_object()) throw std::runtime_error("TAO leakage merge contract must be an object");
            exact_string(merge, "normalized_denominator",
                "Selected=PassAll; selected W row sum over all Y flows");
            contract_found = true;
        }
        if (!contract_found) throw std::runtime_error("Selected TAO leakage lacks a denominator contract");
        diagnostics.schema = "tao-coincidence-matrices-v1";
        diagnostics.selection_stage = "Selected=PassAll";
        diagnostics.normalization_semantics = "conditional_selected_all_y_flow_W_over_D";
        diagnostics.selection_conditioned_ansatz = true;
        return {"Weighted_Response/SumW_Selected", "Weighted_Response/SumW2_Selected",
                "Denominators/SumW_Selected", "Denominators/SumW2_Selected"};
    }
    const auto version = manifest.find("schema_version");
    if (version == manifest.end() || !version->is_number_integer() || *version != 2
        || manifest.contains("matrix_contract")
        || (manifest.contains("merge") && (!manifest.at("merge").is_object()
            || manifest.at("merge").contains("normalized_denominator")))) {
        throw std::runtime_error("unknown/conflicting TAO leakage schema; expected weighted schema_version=2");
    }
    diagnostics.schema = "importance-v2-weight-moments";
    diagnostics.selection_stage = "FV800_true_primary_radius";
    diagnostics.normalization_semantics = "conditional_FV800_all_y_flow_W_over_D";
    return {"Weighted_Response/SumW_FV800", "Weighted_Response/SumW2_FV800",
            "Denominators/SumW_FV800", "Denominators/SumW2_FV800"};
}

[[nodiscard]] auto load_weighted_leakage(const std::filesystem::path& path,
                                         TAOLeakageDiagnostics2026& diagnostics)
    -> TAOResponseMatrix2026 {
    TFile file(path.c_str(), "READ");
    if (file.IsZombie()) throw std::runtime_error("cannot open TAO leakage input: " + path.string());
    const auto contract = leakage_contract(file, diagnostics);
    const auto& w = *require_object<TH2>(file, contract.w);
    const auto& u = *require_object<TH2>(file, contract.u);
    const auto& d = *require_object<TH1>(file, contract.d);
    const auto& p = *require_object<TH2>(file, "Normalized/Energy_leakage_FV800");
    // An independently persisted denominator moment is not replaceable by the
    // row sum used to compute MC diagnostics. If present, it must agree with U.
    auto* denominators = file.GetDirectory("Denominators");
    const auto d2_name = std::string{contract.d2}.substr(std::string{"Denominators/"}.size());
    const TH1* d2 = denominators != nullptr && denominators->GetKey(d2_name.c_str()) != nullptr
        ? require_object<TH1>(file, contract.d2) : nullptr;
    if (d2 != nullptr) {
        if (d2->GetDimension() != 1) throw std::runtime_error("TAO leakage SumW2 denominator must be 1D");
        require_same_axis(*w.GetXaxis(), *d2->GetXaxis());
        diagnostics.denominator_sumw2_independently_checked = true;
    }
    if (d.GetDimension() != 1) throw std::runtime_error("TAO leakage denominator must be 1D");
    require_same_axis(*w.GetXaxis(), *d.GetXaxis());
    for (const auto* matrix : {&u, &p}) {
        require_same_axis(*w.GetXaxis(), *matrix->GetXaxis());
        require_same_axis(*w.GetYaxis(), *matrix->GetYaxis());
    }
    validate_axis(*w.GetYaxis());
    auto kernel = matrix_from_histogram(w);
    diagnostics.source_file = std::filesystem::absolute(path).lexically_normal();
    diagnostics.probability_kernel = true;
    const auto rows = static_cast<std::size_t>(w.GetNbinsX()) + 2U;
    diagnostics.denominator_sumw.resize(rows);
    diagnostics.denominator_sumw2.resize(rows);
    diagnostics.effective_events.resize(rows);
    diagnostics.ordinary_retained.resize(rows);
    diagnostics.y_underflow.resize(rows);
    diagnostics.y_overflow.resize(rows);
    diagnostics.ordinary_ratio_variance.resize(rows);
    auto nonnegative = [](double value) {
        if (!std::isfinite(value) || value < 0.0) {
            throw std::runtime_error("TAO weighted leakage contains nonfinite/negative moments");
        }
    };
    for (int x = 0; x <= w.GetNbinsX() + 1; ++x) {
        const double denominator = d.GetBinContent(x);
        nonnegative(denominator);
        double sumw = 0.0, sumu = 0.0, ordinary_w = 0.0, ordinary_u = 0.0;
        for (int y = 0; y <= w.GetNbinsY() + 1; ++y) {
            const double weight = w.GetBinContent(x, y);
            const double moment = u.GetBinContent(x, y);
            const double probability = p.GetBinContent(x, y);
            nonnegative(weight); nonnegative(moment); nonnegative(probability);
            if ((weight == 0.0) != (moment == 0.0)) {
                throw std::runtime_error("TAO leakage W/U support mismatch");
            }
            const double expected = denominator > 0.0 ? weight / denominator : 0.0;
            if ((denominator == 0.0 && weight != 0.0)
                || std::abs(probability - expected) > 1.0e-10 + 1.0e-7 * expected) {
                throw std::runtime_error("TAO leakage P differs from W/D (including flow)");
            }
            sumw += weight; sumu += moment;
            if (y > 0 && y <= w.GetNbinsY()) {
                ordinary_w += weight; ordinary_u += moment;
                if (x > 0 && x <= w.GetNbinsX()) {
                    kernel.values[static_cast<std::size_t>(x - 1) * kernel.output_bins
                                  + static_cast<std::size_t>(y - 1)] = expected;
                }
            }
        }
        if (!std::isfinite(sumw) || !std::isfinite(sumu)
            || std::abs(sumw - denominator) > 1.0e-10 + 1.0e-7 * denominator) {
            throw std::runtime_error("TAO leakage all-Y-flow sum W differs from D");
        }
        if (d2 != nullptr) {
            const double independent_sumu = d2->GetBinContent(x);
            nonnegative(independent_sumu);
            if (std::abs(sumu - independent_sumu) > 1.0e-10 + 1.0e-7 * independent_sumu
                || (denominator == 0.0 && independent_sumu != 0.0)) {
                throw std::runtime_error("TAO leakage all-Y-flow sum U differs from independent denominator SumW2");
            }
        }
        const auto row = static_cast<std::size_t>(x);
        diagnostics.denominator_sumw[row] = denominator;
        diagnostics.denominator_sumw2[row] = sumu;
        if (denominator == 0.0) continue; // Explicit zero row, never an identity fallback.
        if (sumu <= 0.0) throw std::runtime_error("TAO leakage populated row lacks SumW2");
        const double retained = ordinary_w / denominator;
        diagnostics.effective_events[row] = (denominator / sumu) * denominator;
        diagnostics.ordinary_retained[row] = retained;
        diagnostics.y_underflow[row] = w.GetBinContent(x, 0) / denominator;
        diagnostics.y_overflow[row] = w.GetBinContent(x, w.GetNbinsY() + 1) / denominator;
        diagnostics.ordinary_ratio_variance[row] =
            ((1.0 - retained) * (1.0 - retained) * ordinary_u
             + retained * retained * (sumu - ordinary_u)) / denominator / denominator;
        if (!std::isfinite(diagnostics.effective_events[row])
            || !std::isfinite(diagnostics.ordinary_ratio_variance[row])) {
            throw std::runtime_error("TAO leakage MC diagnostics overflow");
        }
    }
    return kernel;
}

void enforce_unsupported_input(const std::vector<double>& counts,
                               const std::vector<double>& probabilities,
                               double threshold) {
    if (probabilities.empty()) return; // Official raw-count path is unchanged.
    if (counts.size() != probabilities.size()) throw std::invalid_argument("TAO loss gate dimensions differ");
    double input = 0.0, unsupported = 0.0;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        if (!std::isfinite(counts[i])) throw std::invalid_argument("nonfinite TAO response count");
        input += std::abs(counts[i]);
        unsupported += std::abs(counts[i]) * probabilities[i];
    }
    if (!std::isfinite(input) || !std::isfinite(unsupported)) {
        throw std::invalid_argument("TAO input loss gate overflow");
    }
    if (input > 0.0 && unsupported / input > threshold) {
        throw std::runtime_error("TAO unsupported-input loss exceeds configured threshold: "
                                 + std::to_string(unsupported / input));
    }
}

[[nodiscard]] auto rebin_counts(const std::vector<double>& input_counts,
                                const std::vector<double>& input_edges,
                                const std::vector<double>& output_edges) -> std::vector<double> {
    if (input_edges.size() != input_counts.size() + 1U) {
        throw std::invalid_argument("invalid response rebinning input dimensions");
    }
    auto output = std::vector<double>(output_edges.size() - 1U, 0.0);
    for (std::size_t i = 0; i < input_counts.size(); ++i) {
        const double width = input_edges[i + 1U] - input_edges[i];
        if (width <= 0.0) {
            continue;
        }
        for (std::size_t j = 0; j + 1U < output_edges.size(); ++j) {
            const double overlap = std::min(input_edges[i + 1U], output_edges[j + 1U])
                                 - std::max(input_edges[i], output_edges[j]);
            if (overlap > 0.0) {
                output[j] += input_counts[i] * overlap / width;
            }
        }
    }
    return output;
}

[[nodiscard]] auto multiply_response(const std::vector<double>& input,
                                     const TAOResponseMatrix2026& matrix) -> std::vector<double> {
    if (static_cast<int>(input.size()) != matrix.input_bins) {
        throw std::invalid_argument("response matrix input dimension mismatch");
    }
    auto output = std::vector<double>(static_cast<std::size_t>(matrix.output_bins), 0.0);
    for (int ix = 0; ix < matrix.input_bins; ++ix) {
        for (int iy = 0; iy < matrix.output_bins; ++iy) {
            output[static_cast<std::size_t>(iy)] +=
                input[static_cast<std::size_t>(ix)]
                * matrix.values[static_cast<std::size_t>(ix) * static_cast<std::size_t>(matrix.output_bins)
                              + static_cast<std::size_t>(iy)];
        }
    }
    return output;
}

[[nodiscard]] auto build_nl_matrix(const std::vector<double>& edges_mev, TGraph* nl_graph) -> TAOResponseMatrix2026 {
    TAOResponseMatrix2026 mat;
    int n = edges_mev.size() - 1;
    mat.input_bins = n;
    mat.output_bins = n;
    mat.input_edges_mev = edges_mev;
    mat.output_edges_mev = edges_mev;
    mat.values.resize(n * n, 0.0);

    for (int ix = 0; ix < n; ++ix) {
        double low = edges_mev[ix];
        double high = edges_mev[ix+1];
        
        double nl_low = nl_graph->Eval(low);
        double nl_high = nl_graph->Eval(high);
        
        double out_low = low * nl_low;
        double out_high = high * nl_high;
        if (out_high < out_low) std::swap(out_low, out_high);
        
        double width = out_high - out_low;
        if (width <= 0.0) continue;
        
        for (int iy = 0; iy < n; ++iy) {
            double bin_low = edges_mev[iy];
            double bin_high = edges_mev[iy+1];
            
            double overlap_low = std::max(out_low, bin_low);
            double overlap_high = std::min(out_high, bin_high);
            if (overlap_low < overlap_high) {
                mat.values[ix * n + iy] = (overlap_high - overlap_low) / width;
            }
        }
    }
    return mat;
}

[[nodiscard]] auto graph_x_values(const TGraph& graph) -> std::vector<double> {
    auto values = std::vector<double>(static_cast<std::size_t>(graph.GetN()), 0.0);
    for (int i = 0; i < graph.GetN(); ++i) values[static_cast<std::size_t>(i)] = graph.GetPointX(i);
    return values;
}

[[nodiscard]] auto graph_y_values(const TGraph& graph) -> std::vector<double> {
    auto values = std::vector<double>(static_cast<std::size_t>(graph.GetN()), 0.0);
    for (int i = 0; i < graph.GetN(); ++i) values[static_cast<std::size_t>(i)] = graph.GetPointY(i);
    return values;
}

[[nodiscard]] auto interpolate(const std::vector<double>& x,
                               const std::vector<double>& y,
                               double value) -> double {
    if (x.empty() || x.size() != y.size()) return 1.0;
    if (value <= x.front()) return y.front();
    if (value >= x.back()) return y.back();
    const auto upper = std::upper_bound(x.begin(), x.end(), value);
    const auto index = static_cast<std::size_t>(std::distance(x.begin(), upper) - 1);
    const double fraction = (value - x[index]) / (x[index + 1U] - x[index]);
    return y[index] + fraction * (y[index + 1U] - y[index]);
}

[[nodiscard]] auto apply_pulled_nonlinearity(
    const std::vector<double>& input,
    const std::vector<double>& edges_mev,
    const std::vector<double>& energies,
    const std::vector<double>& nominal,
    const std::array<std::vector<double>, 5>& pull_curves,
    const TAODetectorResponsePulls2026& pulls,
    double energy_scale_error) -> std::vector<double> {
    auto output = std::vector<double>(input.size(), 0.0);
    auto response = [&](double energy) {
        double value = interpolate(energies, nominal, energy);
        for (std::size_t p = 0; p < pull_curves.size(); ++p) {
            value += pulls.nonlinearity[p]
                * (interpolate(energies, pull_curves[p], energy)
                   - interpolate(energies, nominal, energy));
        }
        return value * (1.0 + pulls.energy_scale * energy_scale_error);
    };
    for (std::size_t i = 0; i < input.size(); ++i) {
        double low = edges_mev[i] * response(edges_mev[i]);
        double high = edges_mev[i + 1U] * response(edges_mev[i + 1U]);
        if (high < low) std::swap(low, high);
        const double width = high - low;
        if (width <= 0.0) continue;
        auto first = std::upper_bound(edges_mev.begin(), edges_mev.end(), low);
        std::size_t j = first == edges_mev.begin()
            ? 0U : static_cast<std::size_t>(std::distance(edges_mev.begin(), first) - 1);
        while (j < output.size() && edges_mev[j] < high) {
            const double overlap = std::min(high, edges_mev[j + 1U])
                                 - std::max(low, edges_mev[j]);
            if (overlap > 0.0) output[j] += input[i] * overlap / width;
            ++j;
        }
    }
    return output;
}

[[nodiscard]] auto apply_pulled_resolution(
    const std::vector<double>& input,
    const std::vector<double>& edges_mev,
    double a, double b, double c) -> std::vector<double> {
    auto output = std::vector<double>(input.size(), 0.0);
    constexpr double kSupportSigma = 6.0;
    for (std::size_t i = 0; i < input.size(); ++i) {
        const double mean = 0.5 * (edges_mev[i] + edges_mev[i + 1U]);
        const double sigma = std::sqrt(a * a * mean + b * b * mean * mean + c * c);
        if (sigma <= 0.0) continue;
        const double support_low = mean - kSupportSigma * sigma;
        const double support_high = mean + kSupportSigma * sigma;
        auto first = std::upper_bound(edges_mev.begin(), edges_mev.end(), support_low);
        std::size_t j = first == edges_mev.begin()
            ? 0U : static_cast<std::size_t>(std::distance(edges_mev.begin(), first) - 1);
        const double denominator = std::sqrt(2.0) * sigma;
        while (j < output.size() && edges_mev[j] < support_high) {
            const double probability = 0.5 * (
                std::erf((edges_mev[j + 1U] - mean) / denominator)
                - std::erf((edges_mev[j] - mean) / denominator));
            if (probability > 0.0) output[j] += input[i] * probability;
            ++j;
        }
    }
    return output;
}

// Sparse right-hand operators preserve the native input basis: every returned
// row remains the response to one unit count in that native bin. In particular,
// no nominal spectrum (or source-column average) enters this construction.
struct SparseResponse {
    int output_bins{0};
    std::vector<std::size_t> row_offsets{0U};
    std::vector<std::size_t> output_indices{};
    std::vector<double> weights{};
};

[[nodiscard]] auto sparse_rebin(const std::vector<double>& input_edges,
                                 const std::vector<double>& output_edges) -> SparseResponse {
    auto result = SparseResponse{};
    result.output_bins = static_cast<int>(output_edges.size() - 1U);
    for (std::size_t i = 0; i + 1U < input_edges.size(); ++i) {
        const double width = input_edges[i + 1U] - input_edges[i];
        if (width > 0.0) {
            const auto first = std::upper_bound(output_edges.begin(), output_edges.end(), input_edges[i]);
            std::size_t j = first == output_edges.begin()
                ? 0U : static_cast<std::size_t>(std::distance(output_edges.begin(), first) - 1);
            while (j + 1U < output_edges.size() && output_edges[j] < input_edges[i + 1U]) {
                const double overlap = std::min(input_edges[i + 1U], output_edges[j + 1U])
                                     - std::max(input_edges[i], output_edges[j]);
                if (overlap > 0.0) {
                    result.output_indices.push_back(j);
                    result.weights.push_back(overlap / width);
                }
                ++j;
            }
        }
        result.row_offsets.push_back(result.weights.size());
    }
    return result;
}

[[nodiscard]] auto sparse_matrix(const TAOResponseMatrix2026& matrix,
                                  bool row_normalized) -> SparseResponse {
    auto result = SparseResponse{};
    result.output_bins = matrix.output_bins;
    for (int i = 0; i < matrix.input_bins; ++i) {
        const auto start = static_cast<std::size_t>(i) * static_cast<std::size_t>(matrix.output_bins);
        double normalization = 1.0;
        if (row_normalized) {
            normalization = 0.0;
            for (int j = 0; j < matrix.output_bins; ++j) {
                normalization += matrix.values[start + static_cast<std::size_t>(j)];
            }
        }
        if (normalization > 0.0) {
            for (int j = 0; j < matrix.output_bins; ++j) {
                const double value = matrix.values[start + static_cast<std::size_t>(j)];
                if (value != 0.0) {
                    result.output_indices.push_back(static_cast<std::size_t>(j));
                    result.weights.push_back(value / normalization);
                }
            }
        }
        result.row_offsets.push_back(result.weights.size());
    }
    return result;
}

[[nodiscard]] auto compose_sparse(const TAOResponseMatrix2026& left,
                                   const SparseResponse& right,
                                   const std::vector<double>& output_edges) -> TAOResponseMatrix2026 {
    if (right.row_offsets.size() != static_cast<std::size_t>(left.output_bins) + 1U) {
        throw std::invalid_argument("TAO sparse response composition dimension mismatch");
    }
    auto result = TAOResponseMatrix2026{};
    result.input_bins = left.input_bins;
    result.output_bins = right.output_bins;
    result.input_edges_mev = left.input_edges_mev;
    result.output_edges_mev = output_edges;
    result.values.assign(static_cast<std::size_t>(result.input_bins)
                         * static_cast<std::size_t>(result.output_bins), 0.0);
    for (int i = 0; i < left.input_bins; ++i) {
        const auto* input = left.values.data()
                          + static_cast<std::size_t>(i) * static_cast<std::size_t>(left.output_bins);
        auto* output = result.values.data()
                     + static_cast<std::size_t>(i) * static_cast<std::size_t>(result.output_bins);
        for (int k = 0; k < left.output_bins; ++k) {
            const double value = input[k];
            if (value == 0.0) continue;
            const auto index = static_cast<std::size_t>(k);
            for (auto p = right.row_offsets[index]; p < right.row_offsets[index + 1U]; ++p) {
                output[right.output_indices[p]] += value * right.weights[p];
            }
        }
    }
    return result;
}

// NL and resolution have contiguous finite support, so use contiguous inner
// loops rather than indirect CSR writes. This also permits compiler SIMD.
struct BandedResponseRow {
    std::size_t first{0U};
    std::vector<double> weights{};
};

[[nodiscard]] auto compose_banded(const TAOResponseMatrix2026& left,
                                   const std::vector<BandedResponseRow>& right) -> TAOResponseMatrix2026 {
    if (right.size() != static_cast<std::size_t>(left.output_bins)) {
        throw std::invalid_argument("TAO banded response composition dimension mismatch");
    }
    auto result = TAOResponseMatrix2026{};
    result.input_bins = left.input_bins;
    result.output_bins = left.output_bins;
    result.input_edges_mev = left.input_edges_mev;
    result.output_edges_mev = left.output_edges_mev;
    result.unsupported_input_probabilities = left.unsupported_input_probabilities;
    result.unsupported_input_loss_threshold = left.unsupported_input_loss_threshold;
    result.values.assign(left.values.size(), 0.0);
    const auto bins = static_cast<std::size_t>(left.output_bins);
    for (int i = 0; i < left.input_bins; ++i) {
        const auto* input = left.values.data() + static_cast<std::size_t>(i) * bins;
        auto* output = result.values.data() + static_cast<std::size_t>(i) * bins;
        for (std::size_t k = 0; k < bins; ++k) {
            const double value = input[k];
            if (value == 0.0) continue;
            const auto& row = right[k];
            auto* target = output + row.first;
            for (std::size_t j = 0; j < row.weights.size(); ++j) {
                target[j] += value * row.weights[j];
            }
        }
    }
    return result;
}

[[nodiscard]] auto pulled_nonlinearity_operator(
    const std::vector<double>& edges_mev,
    const std::vector<double>& energies,
    const std::vector<double>& nominal,
    const std::array<std::vector<double>, 5>& pull_curves,
    const TAODetectorResponsePulls2026& pulls,
    double energy_scale_error) -> std::vector<BandedResponseRow> {
    auto rows = std::vector<BandedResponseRow>(edges_mev.size() - 1U);
    auto response = [&](double energy) {
        double value = interpolate(energies, nominal, energy);
        for (std::size_t p = 0; p < pull_curves.size(); ++p) {
            value += pulls.nonlinearity[p]
                * (interpolate(energies, pull_curves[p], energy)
                   - interpolate(energies, nominal, energy));
        }
        return value * (1.0 + pulls.energy_scale * energy_scale_error);
    };
    for (std::size_t i = 0; i < rows.size(); ++i) {
        double low = edges_mev[i] * response(edges_mev[i]);
        double high = edges_mev[i + 1U] * response(edges_mev[i + 1U]);
        if (high < low) std::swap(low, high);
        const double width = high - low;
        if (width <= 0.0) continue;
        const auto first = std::upper_bound(edges_mev.begin(), edges_mev.end(), low);
        std::size_t j = first == edges_mev.begin()
            ? 0U : static_cast<std::size_t>(std::distance(edges_mev.begin(), first) - 1);
        rows[i].first = std::min(j, rows.size());
        while (j < rows.size() && edges_mev[j] < high) {
            const double overlap = std::min(high, edges_mev[j + 1U])
                                 - std::max(low, edges_mev[j]);
            rows[i].weights.push_back(overlap > 0.0 ? overlap / width : 0.0);
            ++j;
        }
    }
    return rows;
}

[[nodiscard]] auto pulled_resolution_operator(const std::vector<double>& edges_mev,
                                               double a, double b, double c)
    -> std::vector<BandedResponseRow> {
    auto rows = std::vector<BandedResponseRow>(edges_mev.size() - 1U);
    constexpr double kSupportSigma = 6.0;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const double mean = 0.5 * (edges_mev[i] + edges_mev[i + 1U]);
        const double sigma = std::sqrt(a * a * mean + b * b * mean * mean + c * c);
        if (sigma <= 0.0) continue;
        const double support_low = mean - kSupportSigma * sigma;
        const double support_high = mean + kSupportSigma * sigma;
        const auto first = std::upper_bound(edges_mev.begin(), edges_mev.end(), support_low);
        std::size_t j = first == edges_mev.begin()
            ? 0U : static_cast<std::size_t>(std::distance(edges_mev.begin(), first) - 1);
        rows[i].first = std::min(j, rows.size());
        const double denominator = std::sqrt(2.0) * sigma;
        while (j < rows.size() && edges_mev[j] < support_high) {
            const double probability = 0.5 * (
                std::erf((edges_mev[j + 1U] - mean) / denominator)
                - std::erf((edges_mev[j] - mean) / denominator));
            rows[i].weights.push_back(probability > 0.0 ? probability : 0.0);
            ++j;
        }
    }
    return rows;
}

[[nodiscard]] auto build_smear_matrix(const std::vector<double>& edges_mev, double a, double b, double c) -> TAOResponseMatrix2026 {
    TAOResponseMatrix2026 mat;
    int n = edges_mev.size() - 1;
    mat.input_bins = n;
    mat.output_bins = n;
    mat.input_edges_mev = edges_mev;
    mat.output_edges_mev = edges_mev;
    mat.values.resize(n * n, 0.0);

    for (int ix = 0; ix < n; ++ix) {
        double e_true = 0.5 * (edges_mev[ix] + edges_mev[ix+1]);
        double sigma = std::sqrt(a*a*e_true + b*b*e_true*e_true + c*c);
        
        for (int iy = 0; iy < n; ++iy) {
            double low = edges_mev[iy];
            double high = edges_mev[iy+1];
            
            double erf_high = std::erf((high - e_true) / (std::sqrt(2.0) * sigma));
            double erf_low = std::erf((low - e_true) / (std::sqrt(2.0) * sigma));
            mat.values[ix * n + iy] = 0.5 * (erf_high - erf_low);
        }
    }
    return mat;
}
}  // namespace

auto make_tao_fixed_shift_matrix_2026() -> TAOResponseMatrix2026 {
    auto matrix = TAOResponseMatrix2026{};
    matrix.input_bins = 2700;
    matrix.output_bins = 2240;
    matrix.input_edges_mev.resize(static_cast<std::size_t>(matrix.input_bins) + 1U);
    matrix.output_edges_mev.resize(static_cast<std::size_t>(matrix.output_bins) + 1U);
    // Integer keV endpoints keep the 784 keV shift exact. Integrate overlap of
    // each shifted flat source bin with prompt bins; do not round bin centres
    // or normalize away prompt-axis losses. The upstream IBD cross section
    // supplies the physical threshold; applying it again here to rebinned
    // event counts would introduce a second threshold acceptance factor.
    constexpr int width_kev = 5;
    constexpr int shift_kev = 784;
    constexpr int prompt_min_kev = 800;
    for (int i = 0; i <= matrix.input_bins; ++i) {
        matrix.input_edges_mev[static_cast<std::size_t>(i)] = (1500 + width_kev * i) / 1000.0;
    }
    for (int j = 0; j <= matrix.output_bins; ++j) {
        matrix.output_edges_mev[static_cast<std::size_t>(j)] = (prompt_min_kev + width_kev * j) / 1000.0;
    }
    matrix.values.assign(static_cast<std::size_t>(matrix.input_bins)
                         * static_cast<std::size_t>(matrix.output_bins), 0.0);
    for (int i = 0; i < matrix.input_bins; ++i) {
        const int source_low = 1500 + width_kev * i;
        const int source_high = source_low + width_kev;
        const int low = source_low - shift_kev;
        const int high = source_high - shift_kev;
        const int first = std::max(0, (low - prompt_min_kev) / width_kev);
        const int end = std::min(matrix.output_bins,
            (high - prompt_min_kev + width_kev - 1) / width_kev);
        for (int j = first; j < end; ++j) {
            const int prompt_low = prompt_min_kev + width_kev * j;
            const int overlap = std::max(0, std::min(high, prompt_low + width_kev)
                                             - std::max(low, prompt_low));
            matrix.values[static_cast<std::size_t>(i) * static_cast<std::size_t>(matrix.output_bins)
                          + static_cast<std::size_t>(j)] = overlap / static_cast<double>(width_kev);
        }
    }
    return matrix;
}

TAOChiSquare2026::TAOChiSquare2026(TAOChiSquareOptions2026 options)
        : input_file_{options.input_file},
          background_scale_{options.background_scale},
          energy_scale_error_{options.energy_scale_relative_uncertainty.value_or(-1.0)} {
    if (!std::isfinite(energy_scale_error_) || energy_scale_error_ < 0.0 || energy_scale_error_ >= 1.0) {
        throw std::invalid_argument("TAO requires an explicit energy scale relative uncertainty in [0,1)");
    }
    if (!std::isfinite(background_scale_) || background_scale_ < 0.0) {
        throw std::invalid_argument("TAO background scale must be finite and nonnegative");
    }
    if (options.leakage_input_file.empty()) {
        throw std::invalid_argument("TAO requires an explicit standardized weighted leakage ROOT file");
    }
    if (!std::isfinite(options.unsupported_input_loss_threshold)
        || options.unsupported_input_loss_threshold < 0.0
        || options.unsupported_input_loss_threshold > 1.0) {
        throw std::invalid_argument("TAO unsupported-input threshold must be in [0,1]");
    }
    unsupported_input_loss_threshold_ = options.unsupported_input_loss_threshold;
    leakage_diagnostics_.source_file = std::filesystem::absolute(input_file_).lexically_normal();
    leakage_diagnostics_.unsupported_input_loss_threshold = unsupported_input_loss_threshold_;
    TFile file(input_file_.c_str(), "READ");
    if (!file.IsOpen() || file.IsZombie()) {
        throw std::runtime_error("failed to open TAO 2026 input file: " + input_file_.string());
    }

    auto* tao_dir = file.GetDirectory("tao");
    if (tao_dir == nullptr) throw std::runtime_error("standardized TAO input lacks tao/ directory");
    const auto scalar = [&file](const char* key, bool positive) {
        const double value = require_object<TParameter<double>>(file, key)->GetVal();
        if (!std::isfinite(value) || (positive ? value <= 0.0 : value < 0.0)) {
            throw std::runtime_error(std::string{"invalid standardized TAO scalar: "} + key);
        }
        return value;
    };
    efficiency_ = scalar("tao/selection/Total/Efficiency", true);
    efficiency_sigma_ = scalar("tao/selection/Total/AbsoluteUncertainty", false);
    if (efficiency_ > 1.0 || efficiency_sigma_ > 1.0) {
        throw std::runtime_error("invalid TAO total selection efficiency or absolute uncertainty");
    }
    background_rate_sigma_ = scalar("tao/rates/CandidateRateOffUncertaintyCPD", false)
                            / scalar("tao/rates/CandidateRateOffCPD", true);

    fixed_shift_ibd_matrix_ = make_tao_fixed_shift_matrix_2026();

    leakage_matrix_ = load_weighted_leakage(options.leakage_input_file, leakage_diagnostics_);
    const auto& nl_path = options.nl_input_file;
    TFile nl_file(nl_path.c_str(), "READ");
    if (!nl_file.IsOpen() || nl_file.IsZombie()) {
        throw std::runtime_error("failed to open standalone TAO nonlinearity input: " + nl_path.string());
    }
    auto* nl_graph = require_object<TGraph>(nl_file, "TAO/nominal");
    nl_nominal_energy_mev_ = graph_x_values(*nl_graph);
    nl_nominal_values_ = graph_y_values(*nl_graph);
    const auto invalid_curve = [&nl_path](const std::string& key, const char* reason) {
        throw std::runtime_error("standalone TAO nonlinearity input: " + nl_path.string()
                                 + " [" + key + "]: " + reason);
    };
    const auto invalid_values = [](const std::vector<double>& values) {
        return std::any_of(values.begin(), values.end(), [](double v) {
            return !std::isfinite(v) || v <= 0.0;
        });
    };
    if (nl_nominal_energy_mev_.size() < 2 || invalid_values(nl_nominal_values_)) {
        invalid_curve("TAO/nominal", "expected at least two points with finite positive values");
    }
    for (std::size_t i = 0; i < nl_nominal_energy_mev_.size(); ++i) {
        const auto e = nl_nominal_energy_mev_[i];
        if (!std::isfinite(e) || e < 0.0 || (i > 0 && e <= nl_nominal_energy_mev_[i - 1])) {
            invalid_curve("TAO/nominal", "expected a finite, strictly increasing MeV grid");
        }
    }
    for (std::size_t i = 0; i < nl_pull_values_.size(); ++i) {
        const auto name = std::string{"TAO/pull"} + std::to_string(i);
        const auto* graph = require_object<TGraph>(nl_file, name.c_str());
        const auto gx = graph_x_values(*graph);
        const auto gy = graph_y_values(*graph);
        if (gx != nl_nominal_energy_mev_) {
            invalid_curve(name, "energy grid differs from nominal");
        }
        if (invalid_values(gy)) invalid_curve(name, "expected finite positive values");
        nl_pull_values_[i] = gy;
    }
    nl_matrix_ = build_nl_matrix(leakage_matrix_.output_edges_mev, nl_graph);

    resolution_a_ = scalar("tao/resolution/a", true);
    resolution_b_ = scalar("tao/resolution/b", false);
    resolution_c_ = scalar("tao/resolution/c", false);
    resolution_a_error_ = scalar("tao/resolution/a_uncertainty", false);
    resolution_b_error_ = scalar("tao/resolution/b_uncertainty", false);
    resolution_c_error_ = scalar("tao/resolution/c_uncertainty", false);
    smear_matrix_ = build_smear_matrix(leakage_matrix_.output_edges_mev,
                                       resolution_a_, resolution_b_, resolution_c_);

    const auto* on = require_object<TH1>(*tao_dir, "data");
    const auto* bg = require_object<TH1>(*tao_dir, "background");
    if (on->GetDimension() != 1 || bg->GetDimension() != 1 || on->GetNbinsX() < 1) {
        throw std::runtime_error("standardized TAO data/background spectra must be nonempty and 1D");
    }
    require_same_axis(*on->GetXaxis(), *bg->GetXaxis());
    if (bg->GetSumw2N() == 0) {
        throw std::runtime_error("tao/background requires stored bin errors for the scaled reactor-off variance");
    }
    n_bins_ = on->GetNbinsX();
    for (const int flow : {0, n_bins_ + 1}) {
        if (on->GetBinContent(flow) != 0.0 || bg->GetBinContent(flow) != 0.0
            || bg->GetBinError(flow) != 0.0) {
            throw std::runtime_error("standardized TAO spectra must not contain counts or background errors in flow bins");
        }
    }
    data_counts_.reserve(n_bins_);
    background_counts_.reserve(n_bins_);
    background_stat_variance_.reserve(n_bins_);
    data_edges_mev_.reserve(static_cast<std::size_t>(n_bins_) + 1U);
    data_edges_mev_.push_back(on->GetXaxis()->GetBinLowEdge(1));
    for (int i = 1; i <= n_bins_; ++i) {
        const double selected = on->GetBinContent(i);
        const double background = bg->GetBinContent(i);
        const double bg_error = background_scale_ * bg->GetBinError(i);
        if (!std::isfinite(selected) || selected < 0.0
            || !std::isfinite(background) || background < 0.0
            || !std::isfinite(bg_error * bg_error) || !std::isfinite(background_scale_ * background)) {
            throw std::runtime_error("invalid standardized TAO spectrum count or error");
        }
        data_edges_mev_.push_back(on->GetXaxis()->GetBinUpEdge(i));
        data_counts_.push_back(selected);
        background_counts_.push_back(background_scale_ * background);
        background_stat_variance_.push_back(bg_error * bg_error);
    }
    on_days_ = scalar("tao/rates/DAQOnDays", true);
    off_days_ = scalar("tao/rates/DAQOffDays", true);

    TMatrixD covariance(n_bins_, n_bins_);
    for (int i = 0; i < n_bins_; ++i) {
        covariance(i, i) = std::max(data_counts_[static_cast<std::size_t>(i)], 1.0)
                 + background_stat_variance_[static_cast<std::size_t>(i)];
    }

    covariance_.resize(static_cast<std::size_t>(n_bins_) * static_cast<std::size_t>(n_bins_));
    for (int i = 0; i < n_bins_; ++i) {
        for (int j = 0; j < n_bins_; ++j) {
            covariance_[static_cast<std::size_t>(i) * static_cast<std::size_t>(n_bins_) + static_cast<std::size_t>(j)] = covariance(i, j);
        }
    }

    TDecompChol decomposition(covariance);
    if (!decomposition.Decompose()) {
        throw std::runtime_error("TAO 2026 covariance matrix is not positive definite");
    }
    const TMatrixD inverse = decomposition.Invert();
    covariance_inverse_.resize(static_cast<std::size_t>(n_bins_) * static_cast<std::size_t>(n_bins_));
    for (int i = 0; i < n_bins_; ++i) {
        for (int j = 0; j < n_bins_; ++j) {
            covariance_inverse_[static_cast<std::size_t>(i) * static_cast<std::size_t>(n_bins_) + static_cast<std::size_t>(j)] = inverse(i, j);
        }
    }
}

auto TAOResponseMatrix2026::fold(const std::vector<double>& input_counts,
                                  double matrix_normalization) const -> std::vector<double> {
    if (matrix_normalization <= 0.0) {
        throw std::invalid_argument("TAO response matrix normalization must be positive");
    }
    if (static_cast<int>(input_counts.size()) != input_bins) {
        throw std::invalid_argument("TAO response input size does not match matrix");
    }

    enforce_unsupported_input(input_counts, unsupported_input_probabilities,
                              unsupported_input_loss_threshold);
    auto output = std::vector<double>(static_cast<std::size_t>(output_bins), 0.0);
    for (int ix = 0; ix < input_bins; ++ix) {
        for (int iy = 0; iy < output_bins; ++iy) {
            output[static_cast<std::size_t>(iy)] +=
                input_counts[static_cast<std::size_t>(ix)]
                * values[static_cast<std::size_t>(ix) * static_cast<std::size_t>(output_bins)
                       + static_cast<std::size_t>(iy)]
                / matrix_normalization;
        }
    }
    return output;
}

auto TAOResponseMatrix2026::fold_row_normalized(
    const std::vector<double>& input_counts) const -> std::vector<double> {
    if (static_cast<int>(input_counts.size()) != input_bins) {
        throw std::invalid_argument("TAO response input size does not match matrix");
    }
    enforce_unsupported_input(input_counts, unsupported_input_probabilities,
                              unsupported_input_loss_threshold);
    auto output = std::vector<double>(static_cast<std::size_t>(output_bins), 0.0);
    for (int ix = 0; ix < input_bins; ++ix) {
        double row_sum = 0.0;
        for (int iy = 0; iy < output_bins; ++iy) {
            row_sum += values[static_cast<std::size_t>(ix) * static_cast<std::size_t>(output_bins)
                            + static_cast<std::size_t>(iy)];
        }
        if (row_sum <= 0.0) {
            continue;
        }
        for (int iy = 0; iy < output_bins; ++iy) {
            output[static_cast<std::size_t>(iy)] +=
                input_counts[static_cast<std::size_t>(ix)]
                * values[static_cast<std::size_t>(ix) * static_cast<std::size_t>(output_bins)
                       + static_cast<std::size_t>(iy)]
                / row_sum;
        }
    }
    return output;
}

auto TAOResponseMatrix2026::fold_columns(
    const std::vector<std::vector<double>>& columns,
    double matrix_normalization) const -> std::vector<std::vector<double>> {
    if (matrix_normalization <= 0.0) {
        throw std::invalid_argument("TAO response matrix normalization must be positive");
    }
    auto output = std::vector<std::vector<double>>{};
    output.reserve(columns.size());
    for (const auto& column : columns) {
        if (static_cast<int>(column.size()) != input_bins) {
            throw std::invalid_argument("TAO response input size does not match matrix");
        }
        // No per-column unsupported-input gate here: algebraic source-design
        // columns may be narrow or signed and individually unsupported while
        // the physical aggregate remains within budget. Enforce the loss
        // threshold once on the actual spectrum (fold / explicit ledger).
        auto folded = std::vector<double>(static_cast<std::size_t>(output_bins), 0.0);
        for (int i = 0; i < input_bins; ++i) {
            const double count = column[static_cast<std::size_t>(i)];
            // Common-flux source columns occupy only a few native bins.
            if (count == 0.0) continue;
            const auto start = static_cast<std::size_t>(i) * static_cast<std::size_t>(output_bins);
            for (int j = 0; j < output_bins; ++j) {
                folded[static_cast<std::size_t>(j)] += count
                    * values[start + static_cast<std::size_t>(j)] / matrix_normalization;
            }
        }
        output.push_back(std::move(folded));
    }
    return output;
}

auto TAOChiSquare2026::prepare_full_response(
    const std::vector<double>& input_edges_mev,
    const TAODetectorResponsePulls2026& pulls) const -> TAOResponseMatrix2026 {
    if (input_edges_mev.size() < 2U
        || input_edges_mev.size() - 1U > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("invalid TAO prepared response input dimensions");
    }
    for (std::size_t i = 0; i < input_edges_mev.size(); ++i) {
        if (!std::isfinite(input_edges_mev[i])
            || (i > 0U && input_edges_mev[i] <= input_edges_mev[i - 1U])) {
            throw std::invalid_argument("TAO prepared response input edges must be finite and increasing");
        }
    }
    auto base = std::find_if(prepared_base_cache_.begin(), prepared_base_cache_.end(),
        [&](const auto& cached) { return cached.input_edges_mev == input_edges_mev; });
    if (base == prepared_base_cache_.end()) {
        const auto rebin = sparse_rebin(input_edges_mev, fixed_shift_ibd_matrix_.input_edges_mev);
        auto native_to_true = TAOResponseMatrix2026{};
        native_to_true.input_bins = static_cast<int>(input_edges_mev.size() - 1U);
        native_to_true.output_bins = fixed_shift_ibd_matrix_.input_bins;
        native_to_true.input_edges_mev = input_edges_mev;
        native_to_true.output_edges_mev = fixed_shift_ibd_matrix_.input_edges_mev;
        native_to_true.values.assign(static_cast<std::size_t>(native_to_true.input_bins)
                                    * static_cast<std::size_t>(native_to_true.output_bins), 0.0);
        for (int i = 0; i < native_to_true.input_bins; ++i) {
            const auto index = static_cast<std::size_t>(i);
            const auto start = index * static_cast<std::size_t>(native_to_true.output_bins);
            for (auto p = rebin.row_offsets[index]; p < rebin.row_offsets[index + 1U]; ++p) {
                native_to_true.values[start + rebin.output_indices[p]] = rebin.weights[p];
            }
        }
        const auto prompt = compose_sparse(native_to_true, sparse_matrix(fixed_shift_ibd_matrix_, false),
                                            fixed_shift_ibd_matrix_.output_edges_mev);
        const auto leakage_input = compose_sparse(prompt,
            sparse_rebin(fixed_shift_ibd_matrix_.output_edges_mev, leakage_matrix_.input_edges_mev),
            leakage_matrix_.input_edges_mev);
        auto leaked = compose_sparse(leakage_input,
            sparse_matrix(leakage_matrix_, false),
            leakage_matrix_.output_edges_mev);
        if (leakage_diagnostics_.probability_kernel) {
            leaked.unsupported_input_loss_threshold = unsupported_input_loss_threshold_;
            leaked.unsupported_input_probabilities.resize(static_cast<std::size_t>(leaked.input_bins));
            for (int i = 0; i < leaked.input_bins; ++i) {
                const auto start = static_cast<std::size_t>(i) * leakage_input.output_bins;
                double supported = 0.0;
                for (int x = 0; x < leakage_input.output_bins; ++x) {
                    if (leakage_diagnostics_.denominator_sumw[static_cast<std::size_t>(x) + 1U] > 0.0) {
                        supported += leakage_input.values[start + static_cast<std::size_t>(x)];
                    }
                }
                if (!std::isfinite(supported) || supported < 0.0 || supported > 1.0 + 1.0e-7) {
                    throw std::runtime_error("TAO IBD mapping is not a sub-probability operator");
                }
                leaked.unsupported_input_probabilities[static_cast<std::size_t>(i)] =
                    std::clamp(1.0 - supported, 0.0, 1.0);
            }
        }
        prepared_base_cache_.push_back(std::move(leaked));
        base = std::prev(prepared_base_cache_.end());
    }
    const auto nl = pulled_nonlinearity_operator(leakage_matrix_.output_edges_mev,
        nl_nominal_energy_mev_, nl_nominal_values_, nl_pull_values_, pulls, energy_scale_error_);
    const auto resolution = pulled_resolution_operator(leakage_matrix_.output_edges_mev,
        std::max(resolution_a_ + pulls.resolution_a * resolution_a_error_, 1.0e-6),
        std::max(resolution_b_ + pulls.resolution_b * resolution_b_error_, 1.0e-6),
        std::max(resolution_c_ + pulls.resolution_c * resolution_c_error_, 1.0e-6));
    // Do not normalize after NL or smearing: their out-of-axis losses are part
    // of the authoritative pulled chain, including bins crossing +/-6 sigma.
    return compose_banded(compose_banded(*base, nl), resolution);
}

auto TAOChiSquare2026::leakage_fold(const std::vector<double>& counts) const -> std::vector<double> {
    return leakage_matrix_.fold(counts, 1.0);
}

auto TAOChiSquare2026::check_unsupported_input(const std::vector<double>& counts,
                                              const std::vector<double>& edges) const -> void {
    auto base = std::find_if(prepared_base_cache_.begin(), prepared_base_cache_.end(),
        [&](const auto& cached) { return cached.input_edges_mev == edges; });
    if (base == prepared_base_cache_.end()) {
        static_cast<void>(prepare_full_response(edges, {}));
        base = std::find_if(prepared_base_cache_.begin(), prepared_base_cache_.end(),
            [&](const auto& cached) { return cached.input_edges_mev == edges; });
    }
    enforce_unsupported_input(counts, base->unsupported_input_probabilities,
                              unsupported_input_loss_threshold_);
}

auto TAOChiSquare2026::response_loss_ledger(
    const std::vector<double>& counts, const std::vector<double>& edges,
    const TAODetectorResponsePulls2026& pulls) const -> TAOResponseLossLedger2026 {
    auto ledger = TAOResponseLossLedger2026{};
    if (edges.size() != counts.size() + 1U) throw std::invalid_argument("TAO ledger dimensions differ");
    for (std::size_t i = 0; i < edges.size(); ++i) {
        if (!std::isfinite(edges[i]) || (i > 0U && edges[i] <= edges[i - 1U])) {
            throw std::invalid_argument("TAO ledger edges must be finite and increasing");
        }
    }
    for (const double count : counts) {
        if (!std::isfinite(count) || count < 0.0) {
            throw std::invalid_argument("TAO loss ledger requires finite nonnegative counts");
        }
    }
    ledger.input_counts = total(counts);
    const auto truth = rebin_counts(counts, edges, fixed_shift_ibd_matrix_.input_edges_mev);
    ledger.ibd_input_out_of_axis = ledger.input_counts - total(truth);
    const auto prompt = multiply_response(truth, fixed_shift_ibd_matrix_);
    ledger.ibd_mapping_loss = total(truth) - total(prompt);
    const auto input = rebin_counts(prompt, fixed_shift_ibd_matrix_.output_edges_mev,
                                    leakage_matrix_.input_edges_mev);
    ledger.leakage_x_out_of_axis = total(prompt) - total(input);
    if (leakage_diagnostics_.probability_kernel) {
        for (std::size_t x = 0; x < input.size(); ++x) {
            const auto row = x + 1U;
            if (leakage_diagnostics_.denominator_sumw[row] == 0.0) ledger.zero_denominator += input[x];
            ledger.y_underflow += input[x] * leakage_diagnostics_.y_underflow[row];
            ledger.y_overflow += input[x] * leakage_diagnostics_.y_overflow[row];
        }
        auto base = std::find_if(prepared_base_cache_.begin(), prepared_base_cache_.end(),
            [&](const auto& cached) { return cached.input_edges_mev == edges; });
        if (base == prepared_base_cache_.end()) {
            static_cast<void>(prepare_full_response(edges, {}));
            base = std::find_if(prepared_base_cache_.begin(), prepared_base_cache_.end(),
                [&](const auto& cached) { return cached.input_edges_mev == edges; });
        }
        ledger.unsupported_input_counts_by_bin.resize(counts.size());
        for (std::size_t i = 0; i < counts.size(); ++i) {
            ledger.unsupported_input_counts_by_bin[i] = counts[i] * base->unsupported_input_probabilities[i];
        }
    }
    const auto leaked = leakage_fold(input);
    const auto nl = apply_pulled_nonlinearity(leaked, leakage_matrix_.output_edges_mev,
        nl_nominal_energy_mev_, nl_nominal_values_, nl_pull_values_, pulls, energy_scale_error_);
    ledger.nonlinearity_loss = total(leaked) - total(nl);
    const auto reconstructed = apply_pulled_resolution(nl, leakage_matrix_.output_edges_mev,
        std::max(resolution_a_ + pulls.resolution_a * resolution_a_error_, 1.0e-6),
        std::max(resolution_b_ + pulls.resolution_b * resolution_b_error_, 1.0e-6),
        std::max(resolution_c_ + pulls.resolution_c * resolution_c_error_, 1.0e-6));
    const auto window = rebin_counts(reconstructed, leakage_matrix_.output_edges_mev, data_edges_mev_);
    ledger.resolution_loss = total(nl) - total(reconstructed);
    ledger.window_loss = total(reconstructed) - total(window);
    ledger.retained_counts = total(window);
    const double unsupported = ledger.ibd_input_out_of_axis + ledger.ibd_mapping_loss
                             + ledger.leakage_x_out_of_axis + ledger.zero_denominator;
    ledger.unsupported_input_fraction = ledger.input_counts > 0.0
        ? std::max(0.0, unsupported / ledger.input_counts) : 0.0;
    ledger.unsupported_input_exceeds_threshold = leakage_diagnostics_.probability_kernel
        && ledger.unsupported_input_fraction > unsupported_input_loss_threshold_;
    ledger.closure_residual = ledger.input_counts - (unsupported + ledger.y_underflow
        + ledger.y_overflow + ledger.nonlinearity_loss + ledger.resolution_loss
        + ledger.window_loss + ledger.retained_counts);
    return ledger;
}

auto TAOChiSquare2026::fold_full_response(
    const std::vector<double>& counts, const std::vector<double>& edges,
    const TAODetectorResponsePulls2026& pulls, TAOResponseLossLedger2026& ledger) const
    -> std::vector<double> {
    ledger = response_loss_ledger(counts, edges, pulls);
    return fold_full_response(counts, edges, pulls);
}

auto TAOChiSquare2026::load_response_matrix() const -> TAOResponseMatrix2026 {
    return leakage_matrix_;
}

auto TAOChiSquare2026::fold_leakage_response(const std::vector<double>& input_counts,
                                             const std::vector<double>& input_edges_mev) const
    -> std::vector<double> {
    check_unsupported_input(input_counts, input_edges_mev);
    const auto true_energy_counts = rebin_counts(input_counts,
                                                 input_edges_mev,
                                                 fixed_shift_ibd_matrix_.input_edges_mev);
    const auto prompt_counts = multiply_response(true_energy_counts, fixed_shift_ibd_matrix_);

    const auto leakage_input = rebin_counts(prompt_counts,
                                            fixed_shift_ibd_matrix_.output_edges_mev,
                                            leakage_matrix_.input_edges_mev);
    return leakage_fold(leakage_input);
}

auto TAOChiSquare2026::evaluate_globes_signal(const double* rates,
                                              const double* centers_gev,
                                              const double* widths_gev,
                                              int n_bins,
                                              double efficiency) const -> double {
    if (rates == nullptr || centers_gev == nullptr || widths_gev == nullptr || n_bins <= 0
        || efficiency <= 0.0) {
        throw std::invalid_argument("invalid GLoBES TAO rate input");
    }

    auto edges_mev = std::vector<double>{};
    auto counts = std::vector<double>(static_cast<std::size_t>(n_bins), 0.0);
    edges_mev.reserve(static_cast<std::size_t>(n_bins) + 1U);
    edges_mev.push_back(1000.0 * (centers_gev[0] - 0.5 * widths_gev[0]));
    for (int i = 0; i < n_bins; ++i) {
        edges_mev.push_back(1000.0 * (centers_gev[i] + 0.5 * widths_gev[i]));
        counts[static_cast<std::size_t>(i)] = efficiency * rates[i];
    }

    const auto response_counts = fold_leakage_response(counts, edges_mev);
    const auto data_counts = rebin_counts(response_counts,
                                          leakage_matrix_.output_edges_mev,
                                          data_edges_mev_);
    return evaluate(data_counts);
}

auto TAOChiSquare2026::evaluate(const std::vector<double>& signal_counts) const -> double {
    if (static_cast<int>(signal_counts.size()) != n_bins_) {
        throw std::invalid_argument("TAO signal bin count does not match TAO 2026 data");
    }

    auto residual = std::vector<double>(signal_counts.size(), 0.0);
    for (std::size_t i = 0; i < residual.size(); ++i) {
        residual[i] = signal_counts[i] + background_counts_[i] - data_counts_[i];
    }

    double chi2 = 0.0;
    for (int i = 0; i < n_bins_; ++i) {
        for (int j = 0; j < n_bins_; ++j) {
            chi2 += residual[static_cast<std::size_t>(i)]
                 * covariance_inverse_[static_cast<std::size_t>(i) * static_cast<std::size_t>(n_bins_)
                                     + static_cast<std::size_t>(j)]
                 * residual[static_cast<std::size_t>(j)];
        }
    }
    return std::max(chi2, 0.0);
}

}  // namespace jade::juno
namespace jade::juno { 
auto TAOChiSquare2026::fold_full_response(const std::vector<double>& input_counts,
                                          const std::vector<double>& input_edges_mev) const
    -> std::vector<double> {
    check_unsupported_input(input_counts, input_edges_mev);
    const auto true_energy_counts = rebin_counts(input_counts,
                                                 input_edges_mev,
                                                 fixed_shift_ibd_matrix_.input_edges_mev);
    const auto prompt_counts = multiply_response(true_energy_counts, fixed_shift_ibd_matrix_);
    
    // Leakage matrix
    const auto leakage_input = rebin_counts(prompt_counts,
                                            fixed_shift_ibd_matrix_.output_edges_mev,
                                            leakage_matrix_.input_edges_mev);
    const auto leaked_counts = leakage_fold(leakage_input);
    
    // Non-linearity matrix
    const auto nl_counts = multiply_response(leaked_counts, nl_matrix_);
    
    // Smearing matrix
    return multiply_response(nl_counts, smear_matrix_);
}

auto TAOChiSquare2026::fold_full_response(
    const std::vector<double>& input_counts,
    const std::vector<double>& input_edges_mev,
    const TAODetectorResponsePulls2026& pulls) const -> std::vector<double> {
    check_unsupported_input(input_counts, input_edges_mev);
    const auto true_energy_counts = rebin_counts(input_counts,
                                                 input_edges_mev,
                                                 fixed_shift_ibd_matrix_.input_edges_mev);
    const auto prompt_counts = multiply_response(true_energy_counts, fixed_shift_ibd_matrix_);
    const auto leakage_input = rebin_counts(prompt_counts,
                                            fixed_shift_ibd_matrix_.output_edges_mev,
                                            leakage_matrix_.input_edges_mev);
    const auto leaked_counts = leakage_fold(leakage_input);
    const auto nl_counts = apply_pulled_nonlinearity(
        leaked_counts, leakage_matrix_.output_edges_mev,
        nl_nominal_energy_mev_, nl_nominal_values_, nl_pull_values_,
        pulls, energy_scale_error_);
    return apply_pulled_resolution(
        nl_counts, leakage_matrix_.output_edges_mev,
        std::max(resolution_a_ + pulls.resolution_a * resolution_a_error_, 1.0e-6),
        std::max(resolution_b_ + pulls.resolution_b * resolution_b_error_, 1.0e-6),
        std::max(resolution_c_ + pulls.resolution_c * resolution_c_error_, 1.0e-6));
}
}  // namespace jade::juno
