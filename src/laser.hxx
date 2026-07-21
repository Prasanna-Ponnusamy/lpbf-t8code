#pragma once

#include "simulation_data.hxx"

#include <t8_forest/t8_forest_general.h>

double gaussian_volumetric_source(
    const double centroid[3],
    const SimulationData* data);

void apply_laser_heating(
    t8_forest_t forest,
    SimulationData* data,
    double time_step,
    double substrate_height);
