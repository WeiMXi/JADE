/// JUNO and distant-reactor (Daya Bay group) GLoBES experiment initialization.
///
/// Loads experiments/juno/JUNO.glb (157 reconstructed-energy bins, 207.2 days
/// nominal exposure) and experiments/juno/DayaBay.glb. Detector response
/// smearing is applied separately after loading.

#pragma once

#ifdef __cplusplus
extern "C" {
#endif
#include <globes/globes.h>
#ifdef __cplusplus
}
#endif

namespace jade::juno {

/// Initialize the JUNO near-reactor and distant-reactor GLoBES experiments.
void initialize_juno_june(glb_exp* in, int* counter);

}  // namespace jade::juno
