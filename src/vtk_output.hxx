#pragma once

#include "simulation_data.hxx"

#include <t8_forest/t8_forest_general.h>

bool write_vtk(
    t8_forest_t forest,
    const SimulationData* data,
    int output_number,
    double substrate_height);
