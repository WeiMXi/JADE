#pragma once

#include <algorithm>

namespace jade::juno {

inline auto apply_energy_shift(const double* input_spectrum,
                               double* output_spectrum,
                               int bin_count,
                               const double* bin_centers,
                               const double* bin_sizes,
                               double alpha_scale) -> void {
    const double shift_factor = 1.0 + alpha_scale;

    for (int target_bin = 0; target_bin < bin_count; ++target_bin) {
        output_spectrum[target_bin] = 0.0;

        const double target_low =
            (bin_centers[target_bin] - bin_sizes[target_bin] * 0.5) / shift_factor;
        const double target_high =
            (bin_centers[target_bin] + bin_sizes[target_bin] * 0.5) / shift_factor;

        for (int source_bin = 0; source_bin < bin_count; ++source_bin) {
            const double source_low = bin_centers[source_bin] - bin_sizes[source_bin] * 0.5;
            const double source_high = bin_centers[source_bin] + bin_sizes[source_bin] * 0.5;

            const double overlap_low = std::max(target_low, source_low);
            const double overlap_high = std::min(target_high, source_high);

            if (overlap_high > overlap_low) {
                const double overlap_fraction =
                    (overlap_high - overlap_low) / bin_sizes[source_bin];
                output_spectrum[target_bin] += input_spectrum[source_bin] * overlap_fraction;
            }
        }
    }
}

}  // namespace jade::juno
