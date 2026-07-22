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

/*
 * Sensible specific enthalpy relative to 293.15 K.
 * Unit: J/kg.
 */
double sensible_specific_enthalpy(
    MaterialType material,
    double temperature);
    double temperature_from_specific_enthalpy(
    MaterialType material,
    double enthalpy);
