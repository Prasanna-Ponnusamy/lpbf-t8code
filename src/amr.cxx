#include "amr.hxx"

#include <t8_forest/t8_forest_geometrical.h>
#include <t8_schemes/t8_default/t8_default.hxx>

#include <cmath>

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
      centroid[0] - data->laser_x;

  const double dy =
      centroid[1] - data->laser_y;

  const double dz =
      std::abs(
          centroid[2] - data->laser_z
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

  if (level < data->maximum_level &&
      normalized_laser_distance(
          centroid,
          data,
          false
      ) < 1.0) {
    return 1;
  }

  if (is_family &&
      level > data->minimum_level &&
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
 *
 * This follows the same construction sequence as the installed
 * t8_step7_interpolation tutorial.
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
   * each time step changes the level by at most one.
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
 * Transfer temperature from the old forest to the new forest.
 *
 * refine == 0:
 *   unchanged leaf -> direct copy
 *
 * refine == 1:
 *   parent -> all children
 *
 * refine == -1:
 *   children -> arithmetic mean on parent
 *
 * For a hexahedral sibling family all children have equal volume,
 * so the arithmetic mean is the volume-weighted mean.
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
    const CellData parent =
        get_cell(
            old_data,
            first_outgoing
        );

    for (int child = 0;
         child < num_incoming;
         ++child) {
      set_cell(
          new_data,
          first_incoming + child,
          parent
      );
    }
  }
  else if (refine == -1) {
    double temperature_sum =
        0.0;

    for (int child = 0;
         child < num_outgoing;
         ++child) {
      temperature_sum +=
          get_cell(
              old_data,
              first_outgoing + child
          ).temperature;
    }

    set_cell(
        new_data,
        first_incoming,
        CellData{
            temperature_sum /
            static_cast<double>(
                num_outgoing
            )
        }
    );
  }
}

