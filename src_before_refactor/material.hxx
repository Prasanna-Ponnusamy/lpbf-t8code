#ifndef LPBF_MATERIAL_HXX
#define LPBF_MATERIAL_HXX

namespace lpbf
{

enum class MaterialType
{
  substrate = 0,
  powder = 1
};

struct MaterialProperties
{
  double density;
  double conductivity;
  double sensible_specific_heat;
  double effective_specific_heat;
  double liquid_fraction;
};

/*
 * Generic steel-like phase-change properties.
 */
constexpr double ambient_temperature = 293.15;
constexpr double solidus_temperature = 1673.15;
constexpr double liquidus_temperature = 1723.15;
constexpr double latent_heat_of_fusion = 270000.0;

/*
 * Return the material type from the vertical cell-centre position.
 */
MaterialType material_type_from_position(
    double z,
    double domain_height,
    double powder_layer_thickness);

/*
 * Integer value used for VTK output:
 *
 * 0 = substrate
 * 1 = powder
 */
int material_id(MaterialType material);

/*
 * Material-property models.
 */
double density(
    MaterialType material);

double thermal_conductivity(
    MaterialType material,
    double temperature);

double sensible_specific_heat(
    MaterialType material,
    double temperature);

double effective_specific_heat(
    MaterialType material,
    double temperature);

double liquid_fraction(
    double temperature);

MaterialProperties evaluate_material(
    MaterialType material,
    double temperature);

double harmonic_average(
    double value_a,
    double value_b);

} // namespace lpbf

#endif