#pragma once

#include "simulation_data.hxx"

MaterialType material_from_z(
    double z,
    double substrate_height);

double material_density(
    MaterialType material);

double sensible_specific_heat(
    MaterialType material,
    double temperature);
