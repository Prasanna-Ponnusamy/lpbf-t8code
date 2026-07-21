#include "material.hxx"

#include <algorithm>

MaterialType material_from_z(
    const double z,
    const double substrate_height)
{
  return z < substrate_height
      ? MaterialType::Substrate
      : MaterialType::Powder;
}

double material_density(
    const MaterialType material)
{
  return material == MaterialType::Powder
      ? 4500.0
      : 7800.0;
}

double sensible_specific_heat(
    const MaterialType material,
    const double temperature)
{
  constexpr double reference_temperature =
      293.15;

  const double reference_heat_capacity =
      material == MaterialType::Powder
          ? 650.0
          : 600.0;

  return std::clamp(
      reference_heat_capacity +
          0.15 *
          (
              temperature -
              reference_temperature
          ),
      reference_heat_capacity,
      1000.0
  );
}

