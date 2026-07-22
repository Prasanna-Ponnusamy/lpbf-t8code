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


double sensible_specific_enthalpy(
    const MaterialType material,
    const double temperature)
{
  constexpr double reference_temperature = 293.15;
  constexpr double heat_capacity_slope = 0.15;
  constexpr double maximum_heat_capacity = 1000.0;

  const double reference_heat_capacity =
      material == MaterialType::Powder
          ? 650.0
          : 600.0;

  if (temperature <= reference_temperature) {
    return reference_heat_capacity *
        (temperature - reference_temperature);
  }

  const double clamp_temperature =
      reference_temperature +
      (maximum_heat_capacity - reference_heat_capacity) /
          heat_capacity_slope;

  const double linear_upper_temperature =
      std::min(
          temperature,
          clamp_temperature
      );

  const double delta_temperature =
      linear_upper_temperature -
      reference_temperature;

  double enthalpy =
      reference_heat_capacity *
          delta_temperature +
      0.5 *
          heat_capacity_slope *
          delta_temperature *
          delta_temperature;

  if (temperature > clamp_temperature) {
    enthalpy +=
        maximum_heat_capacity *
        (temperature - clamp_temperature);
  }

  return enthalpy;
}
double temperature_from_specific_enthalpy(
    const MaterialType material,
    const double target_enthalpy)
{
  constexpr double reference_temperature =
      293.15;

  double lower =
      reference_temperature;

  double upper =
      3000.0;

  if (target_enthalpy <= 0.0) {
    const double cp =
        material == MaterialType::Powder
            ? 650.0
            : 600.0;

    return reference_temperature +
        target_enthalpy / cp;
  }

  for (int iteration = 0;
       iteration < 60;
       ++iteration) {
    const double middle =
        0.5 * (lower + upper);

    const double enthalpy =
        sensible_specific_enthalpy(
            material,
            middle
        );

    if (enthalpy <
        target_enthalpy) {
      lower =
          middle;
    }
    else {
      upper =
          middle;
    }
  }

  return 0.5 *
      (lower + upper);
}