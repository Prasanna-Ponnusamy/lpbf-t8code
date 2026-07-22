#include "amr.hxx"
#include "material.hxx"

#include <t8_forest/t8_forest_geometrical.h>
#include <t8_schemes/t8_default/t8_default.hxx>

#include <cmath>

namespace
{

/*
 * This must match the substrate height used in main.cxx.
 *
 * Substrate: 0.0000 m <= z < 0.0008 m
 * Powder:    0.0008 m <= z <= 0.0009 m
 */
constexpr double substrate_height =
    0.0008;

} // namespace

CellData get_cell(
    const SimulationData* data,
    const t8_locidx_t local_element)
{
  return *static_cast<CellData*>(
      t8_sc_array_index_locidx(
          data->element_data,
          local_element
      )
  );
}

void set_cell(
    SimulationData* data,
    const t8_locidx_t local_element,
    const CellData& value)
{
  *static_cast<CellData*>(
      t8_sc_array_index_locidx(
          data->element_data,
          local_element
      )
  ) = value;
}

static double normalized_laser_distance(
    const double centroid[3],
    const SimulationData* data,
    const bool use_coarsening_region)
{
  const double radius_xy =
      use_coarsening_region
          ? data->coarsen_radius_xy
          : data->refine_radius_xy;

  const double depth =
      use_coarsening_region
          ? data->coarsen_depth
          : data->refine_depth;

  const double dx =
      centroid[0] -
      data->laser_x;

  const double dy =
      centroid[1] -
      data->laser_y;

  const double dz =
      std::abs(
          centroid[2] -
          data->laser_z
      );

  return std::sqrt(
      (
          dx * dx +
          dy * dy
      ) /
      (
          radius_xy *
          radius_xy
      ) +
      (
          dz * dz
      ) /
      (
          depth *
          depth
      )
  );
}

/*
 * Refine leaves inside the smaller moving ellipsoid.
 * Coarsen complete families outside the larger ellipsoid.
 */
static int adapt_callback(
    t8_forest_t forest,
    t8_forest_t forest_from,
    const t8_locidx_t which_tree,
    const t8_eclass_t tree_class,
    [[maybe_unused]] const t8_locidx_t lelement_id,
    const t8_scheme* scheme,
    const int is_family,
    [[maybe_unused]] const int num_elements,
    t8_element_t* elements[])
{
  const auto* data =
      static_cast<const SimulationData*>(
          t8_forest_get_user_data(
              forest
          )
      );

  T8_ASSERT(data != nullptr);

  const int level =
      scheme->element_get_level(
          tree_class,
          elements[0]
      );

  double centroid[3] = {
      0.0,
      0.0,
      0.0
  };

  t8_forest_element_centroid(
      forest_from,
      which_tree,
      elements[0],
      centroid
  );

  if (level <
          data->maximum_level &&
      normalized_laser_distance(
          centroid,
          data,
          false
      ) < 1.0) {
    return 1;
  }

  if (is_family &&
      level >
          data->minimum_level &&
      normalized_laser_distance(
          centroid,
          data,
          true
      ) > 1.0) {
    return -1;
  }

  return 0;
}

/*
 * Create and commit a forest adapted from forest_from.
 */
t8_forest_t adapt_forest(
    t8_forest_t forest_from,
    SimulationData* new_data)
{
  t8_forest_t forest_new =
      nullptr;

  t8_forest_init(
      &forest_new
  );

  /*
   * recursive = 0:
   * each adaptation changes the level by at most one.
   */
  t8_forest_set_adapt(
      forest_new,
      forest_from,
      adapt_callback,
      0
  );

  t8_forest_set_user_data(
      forest_new,
      new_data
  );

  t8_forest_commit(
      forest_new
  );

  return forest_new;
}

/*
 * Transfer thermal state from the old forest to the new forest.
 *
 * refine == 0:
 *   unchanged leaf -> direct copy
 *
 * refine == 1:
 *   parent -> all children
 *
 * refine == -1:
 *   children -> mass- and material-aware enthalpy restriction
 */
void replace_temperature(
    t8_forest_t forest_old,
    t8_forest_t forest_new,
    const t8_locidx_t which_tree,
    [[maybe_unused]] const t8_eclass_t tree_class,
    [[maybe_unused]] const t8_scheme* scheme,
    const int refine,
    const int num_outgoing,
    t8_locidx_t first_outgoing,
    const int num_incoming,
    t8_locidx_t first_incoming)
{
  const auto* old_data =
      static_cast<const SimulationData*>(
          t8_forest_get_user_data(
              forest_old
          )
      );

  auto* new_data =
      static_cast<SimulationData*>(
          t8_forest_get_user_data(
              forest_new
          )
      );

  T8_ASSERT(old_data != nullptr);
  T8_ASSERT(new_data != nullptr);

  /*
   * Preserve tree-local indices because t8's element access and
   * centroid functions use indices local to the current tree.
   */
  const t8_locidx_t first_outgoing_in_tree =
      first_outgoing;

  const t8_locidx_t first_incoming_in_tree =
      first_incoming;

  /*
   * Convert tree-local indices into forest-local data-array indices.
   */
  first_outgoing +=
      t8_forest_get_tree_element_offset(
          forest_old,
          which_tree
      );

  first_incoming +=
      t8_forest_get_tree_element_offset(
          forest_new,
          which_tree
      );

  if (refine == 0) {
    /*
     * Unchanged leaf: direct state copy.
     */
    set_cell(
        new_data,
        first_incoming,
        get_cell(
            old_data,
            first_outgoing
        )
    );
  }
else if (refine == 1) {
  /*
   * Conservative refinement:
   *
   * The old parent may be classified as a different material
   * from some of its new children near the substrate/powder
   * interface.
   *
   * Find one common child temperature such that the total
   * thermal energy of all children equals the old parent energy.
   */
  T8_ASSERT(num_outgoing == 1);
  T8_ASSERT(num_incoming > 0);

  const t8_element_t* parent_element =
      t8_forest_get_leaf_element_in_tree(
          forest_old,
          which_tree,
          first_outgoing_in_tree
      );

  T8_ASSERT(parent_element != nullptr);

  double parent_centroid[3] = {
      0.0,
      0.0,
      0.0
  };

  t8_forest_element_centroid(
      forest_old,
      which_tree,
      parent_element,
      parent_centroid
  );

  const MaterialType parent_material =
      material_from_z(
          parent_centroid[2],
          substrate_height
      );

  const double parent_temperature =
      get_cell(
          old_data,
          first_outgoing
      ).temperature;

  const double parent_volumetric_enthalpy =
      material_density(
          parent_material
      ) *
      sensible_specific_enthalpy(
          parent_material,
          parent_temperature
      );

  /*
   * For equal-volume children, conservation requires:
   *
   * average_i[rho_i h_i(T_child)]
   *     = rho_parent h_parent(T_parent)
   *
   * We use one common child temperature and solve this equation
   * by bisection.
   */
  auto average_child_volumetric_enthalpy =
      [&](const double temperature) {
        double sum =
            0.0;

        for (int child = 0;
             child < num_incoming;
             ++child) {
          const t8_locidx_t child_index_in_tree =
              first_incoming_in_tree +
              child;

          const t8_element_t* child_element =
              t8_forest_get_leaf_element_in_tree(
                  forest_new,
                  which_tree,
                  child_index_in_tree
              );

          T8_ASSERT(child_element != nullptr);

          double child_centroid[3] = {
              0.0,
              0.0,
              0.0
          };

          t8_forest_element_centroid(
              forest_new,
              which_tree,
              child_element,
              child_centroid
          );

          const MaterialType child_material =
              material_from_z(
                  child_centroid[2],
                  substrate_height
              );

          sum +=
              material_density(
                  child_material
              ) *
              sensible_specific_enthalpy(
                  child_material,
                  temperature
              );
        }

        return sum /
            static_cast<double>(
                num_incoming
            );
      };

  double lower_temperature =
      100.0;

  double upper_temperature =
      3000.0;

  /*
   * Expand the upper bound if necessary.
   */
  while (
      average_child_volumetric_enthalpy(
          upper_temperature
      ) <
      parent_volumetric_enthalpy
  ) {
    upper_temperature *=
        1.5;

    T8_ASSERT(
        upper_temperature <
        100000.0
    );
  }

  for (int iteration = 0;
       iteration < 80;
       ++iteration) {
    const double middle_temperature =
        0.5 *
        (
            lower_temperature +
            upper_temperature
        );

    const double middle_volumetric_enthalpy =
        average_child_volumetric_enthalpy(
            middle_temperature
        );

    if (middle_volumetric_enthalpy <
        parent_volumetric_enthalpy) {
      lower_temperature =
          middle_temperature;
    }
    else {
      upper_temperature =
          middle_temperature;
    }
  }

  const double child_temperature =
      0.5 *
      (
          lower_temperature +
          upper_temperature
      );

  for (int child = 0;
       child < num_incoming;
       ++child) {
    set_cell(
        new_data,
        first_incoming + child,
        CellData{
            child_temperature
        }
    );
  }
}
  else if (refine == -1) {
    /*
     * Hexahedral siblings have equal volume.
     *
     * Child energy:
     *
     *     E_i = rho_i * h_i * V_child
     *
     * Parent energy:
     *
     *     E_parent =
     *         rho_parent * h_parent * V_parent
     *
     * Since V_parent = num_children * V_child:
     *
     *     rho_parent * h_parent
     *       = average(rho_i * h_i)
     *
     * Therefore:
     *
     *     h_parent =
     *       average(rho_i * h_i) / rho_parent
     */
    T8_ASSERT(num_outgoing > 0);
    T8_ASSERT(num_incoming == 1);

    double volumetric_enthalpy_sum =
        0.0;

    for (int child = 0;
         child < num_outgoing;
         ++child) {
      const t8_locidx_t child_index_in_tree =
          first_outgoing_in_tree +
          child;

      const t8_element_t* child_element =
          t8_forest_get_leaf_element_in_tree(
              forest_old,
              which_tree,
              child_index_in_tree
          );

      T8_ASSERT(child_element != nullptr);

      double child_centroid[3] = {
          0.0,
          0.0,
          0.0
      };

      t8_forest_element_centroid(
          forest_old,
          which_tree,
          child_element,
          child_centroid
      );

      const MaterialType child_material =
          material_from_z(
              child_centroid[2],
              substrate_height
          );

      const double child_temperature =
          get_cell(
              old_data,
              first_outgoing + child
          ).temperature;

      const double child_density =
          material_density(
              child_material
          );

      const double child_specific_enthalpy =
          sensible_specific_enthalpy(
              child_material,
              child_temperature
          );

      volumetric_enthalpy_sum +=
          child_density *
          child_specific_enthalpy;
    }

    const double average_volumetric_enthalpy =
        volumetric_enthalpy_sum /
        static_cast<double>(
            num_outgoing
        );

    const t8_element_t* parent_element =
        t8_forest_get_leaf_element_in_tree(
            forest_new,
            which_tree,
            first_incoming_in_tree
        );

    T8_ASSERT(parent_element != nullptr);

    double parent_centroid[3] = {
        0.0,
        0.0,
        0.0
    };

    t8_forest_element_centroid(
        forest_new,
        which_tree,
        parent_element,
        parent_centroid
    );

    const MaterialType parent_material =
        material_from_z(
            parent_centroid[2],
            substrate_height
        );

    const double parent_density =
        material_density(
            parent_material
        );

    T8_ASSERT(parent_density > 0.0);

    const double parent_specific_enthalpy =
        average_volumetric_enthalpy /
        parent_density;

    const double parent_temperature =
        temperature_from_specific_enthalpy(
            parent_material,
            parent_specific_enthalpy
        );

    set_cell(
        new_data,
        first_incoming,
        CellData{
            parent_temperature
        }
    );
  }
}
