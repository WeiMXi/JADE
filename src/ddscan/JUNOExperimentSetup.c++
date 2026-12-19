/// JUNO and distant-reactor GLoBES experiment initialization.

#include "JUNOExperimentSetup.h++"

#include "jade_paths.h++"

#include <stdexcept>

namespace jade::juno {

void initialize_juno_june(glb_exp* in, int* counter) {
    const auto add = [&](const char* name) {
        const auto file = jade::paths::experiment_file("juno", name).string();
        const int before = *counter;
        glbInitExperiment(file.c_str(), in, counter);
        if (*counter != before + 1) throw std::runtime_error("failed to load AEDL: " + file);
    };
    add("JUNO.glb");
    add("DayaBay.glb");
}

}  // namespace jade::juno
