#include "laser.hxx"

#include "amr.hxx"
#include "material.hxx"

#include <t8_forest/t8_forest_geometrical.h>
#include <t8_schemes/t8_default/t8_default.hxx>

#include <algorithm>
#include <array>
#include <cmath>

namespace
{

std::array<double, 3> element_size(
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
      std::ldexp(
          1.0,
          level
      );

  return {
      domain_size[0] / divisor,
      domain_size[1] / divisor,
      domain_size[2] / divisor
  };
}

} // namespace

double gaussian_volumetric_source(
    const double position[3],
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
      position[0] -
      data->laser_x;

  const double dy =
      position[1] -
      data->laser_y;

  const double radial_distance_squared =
      dx * dx +
      dy * dy;

  const double depth =
      std::max(
          0.0,
          data->laser_z -
          position[2]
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

double cell_average_laser_source(
    const double centroid[3],
    const std::array<double, 3>& cell_size,
    const SimulationData* data)
{
  /*
   * Two-point Gauss-Legendre coordinates on [-1, 1]:
   *
   *     xi = +/- 1 / sqrt(3)
   *
   * Mapping to a physical cell of width Delta gives:
   *
   *     xq = xc +/- Delta / (2 sqrt(3))
   *
   * All eight quadrature weights are equal. Dividing their
   * sum by eight gives the cell-average source.
   */
  constexpr double inverse_sqrt_three =
      0.57735026918962576451;

  constexpr double quadrature_coordinates[2] = {
      -inverse_sqrt_three,
      inverse_sqrt_three
  };

  double source_sum =
      0.0;

  for (const double xi :
       quadrature_coordinates) {
    for (const double eta :
         quadrature_coordinates) {
      for (const double zeta :
           quadrature_coordinates) {

        const double quadrature_position[3] = {
            centroid[0] +
                0.5 *
                cell_size[0] *
                xi,

            centroid[1] +
                0.5 *
                cell_size[1] *
                eta,

            centroid[2] +
                0.5 *
                cell_size[2] *
                zeta
        };

        source_sum +=
            gaussian_volumetric_source(
                quadrature_position,
                data
            );
      }
    }
  }

  return source_sum /
      8.0;
}

void apply_laser_heating(
    t8_forest_t forest,
    const t8_scheme* scheme,
    SimulationData* data,
    const double time_step,
    const double substrate_height,
    const std::array<double, 3>& domain_size)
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

      const std::array<double, 3> cell_size =
          element_size(
              scheme,
              element,
              domain_size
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
          cell_average_laser_source(
              centroid,
              cell_size,
              data
          );

      const double density =
          material_density(
              material
          );

      T8_ASSERT(
          density > 0.0
      );

      /*
       * Conservative laser update in specific-enthalpy space:
       *
       *     Delta h = q_average Delta t / rho
       */
      const double old_specific_enthalpy =
          sensible_specific_enthalpy(
              material,
              cell.temperature
          );

      const double specific_enthalpy_increment =
          source *
          time_step /
          density;

      const double new_specific_enthalpy =
          old_specific_enthalpy +
          specific_enthalpy_increment;

      cell.temperature =
          temperature_from_specific_enthalpy(
              material,
              new_specific_enthalpy
          );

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