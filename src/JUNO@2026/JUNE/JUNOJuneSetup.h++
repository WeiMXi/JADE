/// JUNO June 2026 experiment initialization.
///
/// Loads experiments/JUNO@2026/JUNE/JUNO_June.glb with:
///   - 207.2 days exposure
///   - Custom binning (87 bins, 0.04/0.08/0.1/... MeV)
///   - Realistic energy resolution and LS nonlinearity

#pragma once

#ifdef __cplusplus
extern "C" {
#endif
#include <globes/globes.h>
#ifdef __cplusplus
}
#endif

namespace jade::juno {

/// Initialize the JUNO June 2026 detector and matching Daya Bay contribution.
void initialize_juno_june(glb_exp* in, int* counter);

}  // namespace jade::juno
