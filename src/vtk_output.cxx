#include "vtk_output.hxx"

#include "amr.hxx"
#include "laser.hxx"
#include "material.hxx"

#include <t8_forest/t8_forest_geometrical.h>
#include <t8_forest/t8_forest_io.h>

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

bool write_vtk(
    t8_forest_t forest,
    const SimulationData* data,
    const int output_number,
    const double substrate_height)
{
  const t8_locidx_t number_of_local_elements =
      t8_forest_get_local_num_leaf_elements(
          forest
      );

  std::vector<double> temperature(
      static_cast<std::size_t>(
          number_of_local_elements
      )
  );

  std::vector<double> material_id(
      static_cast<std::size_t>(
          number_of_local_elements
      )
  );

  std::vector<double> laser_profile(
      static_cast<std::size_t>(
          number_of_local_elements
      )
  );

  std::vector<double> distance_to_laser_mm(
      static_cast<std::size_t>(
          number_of_local_elements
      )
  );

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

      const std::size_t index =
          static_cast<std::size_t>(
              local_element
          );

      temperature[index] =
          get_cell(
              data,
              local_element
          ).temperature;

      material_id[index] =
          static_cast<double>(
              static_cast<int>(
                  material_from_z(
                      centroid[2],
                      substrate_height
                  )
              )
          );

      const double source =
          gaussian_volumetric_source(
              centroid,
              data
          );

      /*
       * Normalize for visualization only.
       */
      constexpr double pi =
          3.14159265358979323846;

      constexpr double maximum_source =
          2.0 *
          (150.0 * 0.35) /
          (
              pi *
              0.00030 *
              0.00030 *
              0.00005
          );

      laser_profile[index] =
          source /
          maximum_source;

      const double dx =
          centroid[0] -
          data->laser_x;

      const double dy =
          centroid[1] -
          data->laser_y;

      const double dz =
          centroid[2] -
          data->laser_z;

      distance_to_laser_mm[index] =
          1000.0 *
          std::sqrt(
              dx * dx +
              dy * dy +
              dz * dz
          );
    }
  }

  constexpr int number_of_fields =
      4;

  t8_vtk_data_field_t fields[
      number_of_fields
  ];

  fields[0].type =
      T8_VTK_SCALAR;

  std::strcpy(
      fields[0].description,
      "temperature_K"
  );

  fields[0].data =
      temperature.data();

  fields[1].type =
      T8_VTK_SCALAR;

  std::strcpy(
      fields[1].description,
      "material_id_0_substrate_1_powder"
  );

  fields[1].data =
      material_id.data();

  fields[2].type =
      T8_VTK_SCALAR;

  std::strcpy(
      fields[2].description,
      "laser_profile"
  );

  fields[2].data =
      laser_profile.data();

  fields[3].type =
      T8_VTK_SCALAR;

  std::strcpy(
      fields[3].description,
      "distance_to_laser_mm"
  );

  fields[3].data =
      distance_to_laser_mm.data();

  char prefix[256];

  std::snprintf(
      prefix,
      sizeof(prefix),
      "lpbf_amr_stage_b_%04d",
      output_number
  );

  return t8_forest_write_vtk_ext(
      forest,
      prefix,
      1,
      1,
      1,
      1,
      0,
      0,
      0,
      number_of_fields,
      fields
  ) != 0;
}

