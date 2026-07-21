#pragma once

#include "simulation_data.hxx"

#include <array>

#include <t8_forest/t8_forest_general.h>

int apply_adaptive_conduction(
    t8_forest_t forest,
    const t8_scheme* scheme,
    SimulationData* data,
    double time_step,
    int maximum_level,
    const std::array<double, 3>& domain_size,
    double substrate_height,
    double* stable_time_step_out);
