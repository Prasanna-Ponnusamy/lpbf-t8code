#include "material.hxx"

#include <algorithm>

namespace lpbf
{

MaterialType material_type_from_position(
    const double z,
    const double domain_height,
    const double powder_layer_thickness)
{
  const double powder_start =
      domain_height -
      powder_layer_thickness;

  if (z >= powder_start) {
    return MaterialType::powder;
  }

  return MaterialType::substrate;
}

int material_id(
    const MaterialType material)
{
  return static_cast<int>(material);
}

double density(
    const MaterialType material)
{
  switch (material) {
    case MaterialType::substrate:
      return 7800.0;

    case MaterialType::powder:
      return 4500.0;
  }

  return 7800.0;
}

double thermal_conductivity(
    const MaterialType material,
    const double temperature)
{
  if (material == MaterialType::powder) {
    /*
     * Simplified effective powder-bed conductivity.
     *
     * The conductivity increases slightly with temperature but
     * remains much smaller than that of the dense substrate.
     */
    const double conductivity =
        1.0 +
        0.001 *
        (temperature - ambient_temperature);

    return std::clamp(
        conductivity,
        0.5,
        5.0
    );
  }

  /*
   * Simplified dense-metal conductivity.
   */
  const double conductivity =
      20.0 -
      0.008 *
      (temperature - ambient_temperature);

  return std::clamp(
      conductivity,
      10.0,
      25.0
  );
}

double sensible_specific_heat(
    const MaterialType material,
    const double temperature)
{
  if (material == MaterialType::powder) {
    const double heat_capacity =
        650.0 +
        0.15 *
        (temperature - ambient_temperature);

    return std::clamp(
        heat_capacity,
        650.0,
        1050.0
    );
  }

  const double heat_capacity =
      600.0 +
      0.15 *
      (temperature - ambient_temperature);

  return std::clamp(
      heat_capacity,
      600.0,
      1000.0
  );
}

double effective_specific_heat(
    const MaterialType material,
    const double temperature)
{
  double heat_capacity =
      sensible_specific_heat(
          material,
          temperature
      );

  /*
   * Apparent heat-capacity formulation.
   *
   * Latent heat is spread uniformly over the mushy interval.
   */
  if (temperature >= solidus_temperature &&
      temperature <= liquidus_temperature) {

    heat_capacity +=
        latent_heat_of_fusion /
        (
            liquidus_temperature -
            solidus_temperature
        );
  }

  return heat_capacity;
}

double liquid_fraction(
    const double temperature)
{
  if (temperature <= solidus_temperature) {
    return 0.0;
  }

  if (temperature >= liquidus_temperature) {
    return 1.0;
  }

  return
      (
          temperature -
          solidus_temperature
      ) /
      (
          liquidus_temperature -
          solidus_temperature
      );
}

MaterialProperties evaluate_material(
    const MaterialType material,
    const double temperature)
{
  MaterialProperties properties{};

  properties.density =
      density(material);

  properties.conductivity =
      thermal_conductivity(
          material,
          temperature
      );

  properties.sensible_specific_heat =
      sensible_specific_heat(
          material,
          temperature
      );

  properties.effective_specific_heat =
      effective_specific_heat(
          material,
          temperature
      );

  properties.liquid_fraction =
      liquid_fraction(
          temperature
      );

  return properties;
}

double harmonic_average(
    const double value_a,
    const double value_b)
{
  const double denominator =
      value_a +
      value_b;

  if (denominator <= 0.0) {
    return 0.0;
  }

  return
      2.0 *
      value_a *
      value_b /
      denominator;
}

} // namespace lpbf