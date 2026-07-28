#include "verification.hxx"

#include "amr.hxx"

#include "laser.hxx"
#include "material.hxx"

#include <t8_forest/t8_forest_geometrical.h>
#include <t8_schemes/t8_default/t8_default.hxx>

#include <algorithm>
#include <cmath>
#include <limits>

namespace
{

double element_volume(
    const t8_scheme* scheme,
    const t8_element_t* element,
    const std::array<double, 3>& domain_size)
{
  const int level =
      scheme->element_get_level(
          T8_ECLASS_HEX,
          element
      );

  const double divisor =
      std::ldexp(1.0, level);

  return
      (domain_size[0] / divisor) *
      (domain_size[1] / divisor) *
      (domain_size[2] / divisor);
}

} // namespace

EnergyState calculate_energy_state(
    t8_forest_t forest,
    const t8_scheme* scheme,
    const SimulationData* data,
    const std::array<double, 3>& domain_size,
    const double substrate_height)
{
  EnergyState state{
      0.0,
      0.0,
      std::numeric_limits<double>::max(),
      std::numeric_limits<double>::lowest()
  };

  const t8_locidx_t number_of_local_trees =
      t8_forest_get_num_local_trees(forest);

  t8_locidx_t local_element = 0;

  for (t8_locidx_t local_tree = 0;
       local_tree < number_of_local_trees;
       ++local_tree) {

    const t8_locidx_t elements_in_tree =
        t8_forest_get_tree_num_leaf_elements(
            forest,
            local_tree
        );

    for (t8_locidx_t tree_element = 0;
         tree_element < elements_in_tree;
         ++tree_element,
         ++local_element) {

      const t8_element_t* element =
          t8_forest_get_leaf_element_in_tree(
              forest,
              local_tree,
              tree_element
          );

      double centroid[3] = {0.0, 0.0, 0.0};

      t8_forest_element_centroid(
          forest,
          local_tree,
          element,
          centroid
      );

      const double volume =
          element_volume(
              scheme,
              element,
              domain_size
          );

      const MaterialType material =
          material_from_z(
              centroid[2],
              substrate_height
          );

      const CellData cell =
          get_cell(
              data,
              local_element
          );

      const double density =
          material_density(material);

      const double specific_enthalpy =
          sensible_specific_enthalpy(
              material,
              cell.temperature
          );

      state.thermal_energy +=
          density *
          specific_enthalpy *
          volume;

      state.total_volume += volume;

      state.minimum_temperature =
          std::min(
              state.minimum_temperature,
              cell.temperature
          );

      state.maximum_temperature =
          std::max(
              state.maximum_temperature,
              cell.temperature
          );
    }
  }

  T8_ASSERT(
      local_element ==
      t8_forest_get_local_num_leaf_elements(forest)
  );

  return state;
}

double calculate_laser_source_energy(
    t8_forest_t forest,
    const t8_scheme* scheme,
    const SimulationData* data,
    const std::array<double, 3>& domain_size,
    const double time_step)
{
  double source_energy = 0.0;

  const t8_locidx_t number_of_local_trees =
      t8_forest_get_num_local_trees(forest);

  for (t8_locidx_t local_tree = 0;
       local_tree < number_of_local_trees;
       ++local_tree) {

    const t8_locidx_t elements_in_tree =
        t8_forest_get_tree_num_leaf_elements(
            forest,
            local_tree
        );

    for (t8_locidx_t tree_element = 0;
         tree_element < elements_in_tree;
         ++tree_element) {

      const t8_element_t* element =
          t8_forest_get_leaf_element_in_tree(
              forest,
              local_tree,
              tree_element
          );

      double centroid[3] = {0.0, 0.0, 0.0};

      t8_forest_element_centroid(
          forest,
          local_tree,
          element,
          centroid
      );

      const double volume =
          element_volume(
              scheme,
              element,
              domain_size
          );

       const int level =
          scheme->element_get_level(
              T8_ECLASS_HEX,
              element
          );

      const double divisor =
          std::ldexp(
              1.0,
              level
          );

      const std::array<double, 3> cell_size = {
          domain_size[0] / divisor,
          domain_size[1] / divisor,
          domain_size[2] / divisor
      };

      const double source =
          cell_average_laser_source(
              centroid,
              cell_size,
              data
          );

      source_energy +=
          source *
          volume *
          time_step;
    }
  }

  return source_energy;
}
