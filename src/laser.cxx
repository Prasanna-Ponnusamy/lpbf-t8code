#include "laser.hxx"

#include "amr.hxx"
#include "material.hxx"

#include <t8_forest/t8_forest_geometrical.h>

#include <cmath>

double gaussian_volumetric_source(
    const double centroid[3],
    const SimulationData* data)
{
  constexpr double pi =
      3.14159265358979323846;

  constexpr double laser_power =
      150.0;

  constexpr double absorptivity =
      0.35;

  constexpr double laser_radius =
      0.00030;

  constexpr double penetration_depth =
      0.00005;

  const double absorbed_power =
      laser_power *
      absorptivity;

  const double dx =
      centroid[0] -
      data->laser_x;

  const double dy =
      centroid[1] -
      data->laser_y;

  const double radial_distance_squared =
      dx * dx +
      dy * dy;

  const double depth =
      std::max(
          0.0,
          data->laser_z -
          centroid[2]
      );

  /*
   * Ignore negligible source values far below the surface.
   */
  if (depth >
      8.0 *
      penetration_depth) {
    return 0.0;
  }

  const double maximum_source =
      2.0 *
      absorbed_power /
      (
          pi *
          laser_radius *
          laser_radius *
          penetration_depth
      );

  return maximum_source *
      std::exp(
          -2.0 *
          radial_distance_squared /
          (
              laser_radius *
              laser_radius
          )
      ) *
      std::exp(
          -depth /
          penetration_depth
      );
}

void apply_laser_heating(
    t8_forest_t forest,
    SimulationData* data,
    const double time_step,
    const double substrate_height)
{
  const t8_locidx_t number_of_local_trees =
      t8_forest_get_num_local_trees(
          forest
      );

  t8_locidx_t local_element =
      0;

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

      double centroid[3] = {
          0.0,
          0.0,
          0.0
      };

      t8_forest_element_centroid(
          forest,
          local_tree,
          element,
          centroid
      );

      CellData cell =
          get_cell(
              data,
              local_element
          );

      const MaterialType material =
          material_from_z(
              centroid[2],
              substrate_height
          );

      const double source =
          gaussian_volumetric_source(
              centroid,
              data
          );

      const double density =
          material_density(
              material
          );

      const double heat_capacity =
          sensible_specific_heat(
              material,
              cell.temperature
          );

      const double heating_rate =
          source /
          (
              density *
              heat_capacity
          );

      cell.temperature +=
          time_step *
          heating_rate;

      set_cell(
          data,
          local_element,
          cell
      );
    }
  }

  T8_ASSERT(
      local_element ==
      t8_forest_get_local_num_leaf_elements(
          forest
      )
  );
}


