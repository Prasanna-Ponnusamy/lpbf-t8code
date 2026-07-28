#pragma once

#include "simulation_data.hxx"

#include <t8_forest/t8_forest_general.h>

#include <array>

class t8_scheme;

double gaussian_volumetric_source(
    const double position[3],
    const SimulationData* data);

/*
 * Calculate the cell-averaged laser source using
 * 2 x 2 x 2 Gauss-Legendre quadrature.
 *
 * centroid:
 *     Physical cell centroid.
 *
 * cell_size:
 *     Physical cell dimensions in x, y, and z.
 */
double cell_average_laser_source(
    const double centroid[3],
    const std::array<double, 3>& cell_size,
    const SimulationData* data);

void apply_laser_heating(
    t8_forest_t forest,
    const t8_scheme* scheme,
    SimulationData* data,
    double time_step,
    double substrate_height,
    const std::array<double, 3>& domain_size);