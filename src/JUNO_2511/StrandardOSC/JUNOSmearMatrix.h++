#pragma once

#ifdef __cplusplus
extern "C" {
#endif
#include "globes/globes.h"
#ifdef __cplusplus
}
#endif

#include "JUNODetectorPhysics.h++"

namespace jade::juno {

// =========================================================================
// LS nonlinearity configuration for the 2511 setup.
// =========================================================================

inline constexpr LSNonlinearityConfig ls_cfg_2511{
    .coeffs{
        // y = c0 + c1 x + c2 x^2 + c3 x^3 + c4 x^4 + c5 x^5 + c6 x^6
         7.3874175085e-01,
         2.0200904651e-01,
        -6.5949219506e-02,
         1.1924134485e-02,
        -1.2096946688e-03,
         6.4273911049e-05,
        -1.3903186364e-06,
    },
    .ibd_threshold_MeV = 0.784,
    .clamp_min_MeV = 1.0,
    .clamp_max_MeV = 12.0,
};

// =========================================================================
// Initialize the JUNO 2511 and Daya Bay experiments.
// =========================================================================

void initialize_juno(glb_exp* in, int* counter);

}  // namespace jade::juno
