#pragma once

#include "MatchedBuildIdentity.h++"
#include <RVersion.h>
#include <TROOT.h>
#include <ostream>
#include <stdexcept>

namespace stdosc::matched {
inline void require_root_version() {
    if (gROOT->GetVersionInt() != ROOT_VERSION_MAJOR * 10000 + ROOT_VERSION_MINOR * 100 + ROOT_VERSION_PATCH)
        throw std::runtime_error("ROOT compile/runtime version mismatch");
}

inline void identity(std::ostream& out) {
    out << matched_build_identity << "root_runtime=" << gROOT->GetVersion() << '\n';
}
}
