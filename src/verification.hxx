#pragma once

#include "simulation_data.hxx"

#include <array>

#include <t8_forest/t8_forest_general.h>

struct EnergyState
{
  double thermal_energy;
  double total_volume;
  double minimum_temperature;
  double maximum_temperature;
};

EnergyState calculate_energy_state(
    t8_forest_t forest,
    const t8_scheme* scheme,
    const SimulationData* data,
    const std::array<double, 3>& domain_size,
    double substrate_height);

double calculate_laser_source_energy(
    t8_forest_t forest,
    const t8_scheme* scheme,
    const SimulationData* data,
    const std::array<double, 3>& domain_size,
    double time_step);
