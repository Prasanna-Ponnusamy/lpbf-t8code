#include <t8.h>

#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh_examples.h>

#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_geometrical.h>
#include <t8_forest/t8_forest_io.h>
#include <t8_forest/t8_forest_iterate.h>

#include <t8_schemes/t8_default/t8_default.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unordered_map>
#include <utility>
#include <vector>

/*
 * LPBF-AMR Stage B
 * ----------------
 * Genuine adaptive t8code leaf storage with:
 *
 *   - one temperature value per local leaf,
 *   - moving laser-based refinement/coarsening,
 *   - temperature prolongation during refinement,
 *   - temperature restriction during coarsening,
 *   - laser heating on the adaptive leaves,
 *   - conservative face-based heat conduction,
 *   - automatic explicit conduction subcycling,
 *   - coarse-fine face overlap handling,
 *   - VTK output.
 *
 * This validation version is restricted to one MPI rank and one
 * axis-aligned hexahedral coarse tree.
 */

struct CellData
{
  double temperature;
};

struct SimulationData
{
  double laser_x;
  double laser_y;
  double laser_z;

  double refine_radius_xy;
  double coarsen_radius_xy;
  double refine_depth;
  double coarsen_depth;

  int minimum_level;
  int maximum_level;

  sc_array_t* element_data;
};

static CellData get_cell(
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

static void set_cell(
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
static t8_forest_t adapt_forest(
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
static void replace_temperature(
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

enum class MaterialType
{
  Substrate = 0,
  Powder = 1
};

static MaterialType material_from_z(
    const double z,
    const double substrate_height)
{
  return z < substrate_height
      ? MaterialType::Substrate
      : MaterialType::Powder;
}

static double material_density(
    const MaterialType material)
{
  return material == MaterialType::Powder
      ? 4500.0
      : 7800.0;
}

static double sensible_specific_heat(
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

static double gaussian_volumetric_source(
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

static void apply_laser_heating(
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


struct LeafGeometry
{
  t8_locidx_t local_index;
  int level;
  std::array<double, 3> centroid;
  std::array<double, 3> size;
  double volume;
  MaterialType material;
};

struct FacePlaneKey
{
  int axis;
  std::int64_t plane;

  bool operator==(
      const FacePlaneKey& other) const
  {
    return axis == other.axis &&
        plane == other.plane;
  }
};

struct FacePlaneKeyHash
{
  std::size_t operator()(
      const FacePlaneKey& key) const
  {
    const std::size_t first =
        std::hash<int>{}(
            key.axis
        );

    const std::size_t second =
        std::hash<std::int64_t>{}(
            key.plane
        );

    return first ^
        (
            second +
            0x9e3779b97f4a7c15ULL +
            (first << 6U) +
            (first >> 2U)
        );
  }
};

struct FaceRecord
{
  t8_locidx_t cell;
  int side;
  std::int64_t first_min;
  std::int64_t first_max;
  std::int64_t second_min;
  std::int64_t second_max;
};

struct ConductiveInterface
{
  t8_locidx_t first_cell;
  t8_locidx_t second_cell;
  double area;
  double centroid_distance;
};

static double thermal_conductivity(
    const MaterialType material,
    const double temperature)
{
  if (material ==
      MaterialType::Powder) {
    return std::clamp(
        0.80 +
            0.00040 *
            (
                temperature -
                293.15
            ),
        0.80,
        2.00
    );
  }

  return std::clamp(
      20.0 +
          0.0050 *
          (
              temperature -
              293.15
          ),
      20.0,
      30.0
  );
}

static std::vector<LeafGeometry> build_leaf_geometry(
    t8_forest_t forest,
    const t8_scheme* scheme,
    const int maximum_level,
    const std::array<double, 3>& domain_size,
    const double substrate_height)
{
  const t8_locidx_t number_of_elements =
      t8_forest_get_local_num_leaf_elements(
          forest
      );

  std::vector<LeafGeometry> geometry;
  geometry.reserve(
      static_cast<std::size_t>(
          number_of_elements
      )
  );

  const t8_locidx_t number_of_local_trees =
      t8_forest_get_num_local_trees(
          forest
      );

  T8_ASSERT(
      number_of_local_trees ==
      1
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

      double centroid_raw[3] = {
          0.0,
          0.0,
          0.0
      };

      t8_forest_element_centroid(
          forest,
          local_tree,
          element,
          centroid_raw
      );

      const int level =
          scheme->element_get_level(
              T8_ECLASS_HEX,
              element
          );

      T8_ASSERT(
          level <= maximum_level
      );

      const double level_divisor =
          std::ldexp(
              1.0,
              level
          );

      LeafGeometry cell;
      cell.local_index =
          local_element;
      cell.level =
          level;
      cell.centroid = {
          centroid_raw[0],
          centroid_raw[1],
          centroid_raw[2]
      };
      cell.size = {
          domain_size[0] /
              level_divisor,
          domain_size[1] /
              level_divisor,
          domain_size[2] /
              level_divisor
      };
      cell.volume =
          cell.size[0] *
          cell.size[1] *
          cell.size[2];
      cell.material =
          material_from_z(
              centroid_raw[2],
              substrate_height
          );

      geometry.push_back(
          cell
      );
    }
  }

  T8_ASSERT(
      static_cast<t8_locidx_t>(
          geometry.size()
      ) ==
      number_of_elements
  );

  return geometry;
}

static std::vector<ConductiveInterface>
build_conductive_interfaces(
    const std::vector<LeafGeometry>& geometry,
    const int maximum_level,
    const std::array<double, 3>& domain_size)
{
  struct PlaneFaces
  {
    std::vector<FaceRecord> negative;
    std::vector<FaceRecord> positive;
  };

  std::unordered_map<
      FacePlaneKey,
      PlaneFaces,
      FacePlaneKeyHash
  > face_planes;

  const std::int64_t maximum_grid =
      std::int64_t{1}
      << maximum_level;

  for (const LeafGeometry& cell :
       geometry) {

    const std::int64_t span =
        std::int64_t{1}
        << (
            maximum_level -
            cell.level
        );

    std::array<std::int64_t, 3> lower{};
    std::array<std::int64_t, 3> upper{};

    for (int axis = 0;
         axis < 3;
         ++axis) {
      const double normalized_center =
          cell.centroid[axis] /
          domain_size[axis];

      const std::int64_t center_twice =
          std::llround(
              2.0 *
              normalized_center *
              static_cast<double>(
                  maximum_grid
              )
          );

      lower[axis] =
          (
              center_twice -
              span
          ) /
          2;

      upper[axis] =
          lower[axis] +
          span;
    }

    for (int axis = 0;
         axis < 3;
         ++axis) {
      const int first_axis =
          (axis + 1) %
          3;

      const int second_axis =
          (axis + 2) %
          3;

      FaceRecord negative_face{
          cell.local_index,
          -1,
          lower[first_axis],
          upper[first_axis],
          lower[second_axis],
          upper[second_axis]
      };

      FaceRecord positive_face{
          cell.local_index,
          1,
          lower[first_axis],
          upper[first_axis],
          lower[second_axis],
          upper[second_axis]
      };

      face_planes[
          FacePlaneKey{
              axis,
              lower[axis]
          }
      ].negative.push_back(
          negative_face
      );

      face_planes[
          FacePlaneKey{
              axis,
              upper[axis]
          }
      ].positive.push_back(
          positive_face
      );
    }
  }

  std::vector<ConductiveInterface>
      interfaces;

  interfaces.reserve(
      geometry.size() *
      3
  );

  for (const auto& entry :
       face_planes) {

    const int axis =
        entry.first.axis;

    const int first_axis =
        (axis + 1) %
        3;

    const int second_axis =
        (axis + 2) %
        3;

    const PlaneFaces& plane =
        entry.second;

    for (const FaceRecord& positive :
         plane.positive) {
      for (const FaceRecord& negative :
           plane.negative) {

        if (positive.cell ==
            negative.cell) {
          continue;
        }

        const std::int64_t first_overlap =
            std::min(
                positive.first_max,
                negative.first_max
            ) -
            std::max(
                positive.first_min,
                negative.first_min
            );

        const std::int64_t second_overlap =
            std::min(
                positive.second_max,
                negative.second_max
            ) -
            std::max(
                positive.second_min,
                negative.second_min
            );

        if (first_overlap <= 0 ||
            second_overlap <= 0) {
          continue;
        }

        const double first_length =
            domain_size[first_axis] *
            static_cast<double>(
                first_overlap
            ) /
            static_cast<double>(
                maximum_grid
            );

        const double second_length =
            domain_size[second_axis] *
            static_cast<double>(
                second_overlap
            ) /
            static_cast<double>(
                maximum_grid
            );

        const LeafGeometry& first_cell =
            geometry[
                static_cast<std::size_t>(
                    positive.cell
                )
            ];

        const LeafGeometry& second_cell =
            geometry[
                static_cast<std::size_t>(
                    negative.cell
                )
            ];

        const double distance =
            0.5 *
            (
                first_cell.size[axis] +
                second_cell.size[axis]
            );

        interfaces.push_back(
            ConductiveInterface{
                positive.cell,
                negative.cell,
                first_length *
                    second_length,
                distance
            }
        );
      }
    }
  }

  return interfaces;
}

static int apply_adaptive_conduction(
    t8_forest_t forest,
    const t8_scheme* scheme,
    SimulationData* data,
    const double time_step,
    const int maximum_level,
    const std::array<double, 3>& domain_size,
    const double substrate_height,
    double* stable_time_step_out)
{
  const std::vector<LeafGeometry>
      geometry =
          build_leaf_geometry(
              forest,
              scheme,
              maximum_level,
              domain_size,
              substrate_height
          );

  const std::vector<ConductiveInterface>
      interfaces =
          build_conductive_interfaces(
              geometry,
              maximum_level,
              domain_size
          );

  const std::size_t number_of_cells =
      geometry.size();

  std::vector<double> heat_capacity_rate(
      number_of_cells,
      0.0
  );

  for (const ConductiveInterface& interface :
       interfaces) {
    const LeafGeometry& first =
        geometry[
            static_cast<std::size_t>(
                interface.first_cell
            )
        ];

    const LeafGeometry& second =
        geometry[
            static_cast<std::size_t>(
                interface.second_cell
            )
        ];

    const double first_temperature =
        get_cell(
            data,
            first.local_index
        ).temperature;

    const double second_temperature =
        get_cell(
            data,
            second.local_index
        ).temperature;

    const double first_conductivity =
        thermal_conductivity(
            first.material,
            first_temperature
        );

    const double second_conductivity =
        thermal_conductivity(
            second.material,
            second_temperature
        );

    const double harmonic_conductivity =
        2.0 *
        first_conductivity *
        second_conductivity /
        (
            first_conductivity +
            second_conductivity
        );

    const double conductance =
        harmonic_conductivity *
        interface.area /
        interface.centroid_distance;

    heat_capacity_rate[
        static_cast<std::size_t>(
            first.local_index
        )
    ] +=
        conductance;

    heat_capacity_rate[
        static_cast<std::size_t>(
            second.local_index
        )
    ] +=
        conductance;
  }

  double stable_time_step =
      time_step;

  constexpr double explicit_safety =
      0.45;

  for (const LeafGeometry& cell :
       geometry) {
    const std::size_t index =
        static_cast<std::size_t>(
            cell.local_index
        );

    if (heat_capacity_rate[index] <=
        0.0) {
      continue;
    }

    const double temperature =
        get_cell(
            data,
            cell.local_index
        ).temperature;

    const double thermal_mass =
        material_density(
            cell.material
        ) *
        sensible_specific_heat(
            cell.material,
            temperature
        ) *
        cell.volume;

    stable_time_step =
        std::min(
            stable_time_step,
            explicit_safety *
            thermal_mass /
            heat_capacity_rate[index]
        );
  }

  stable_time_step =
      std::max(
          stable_time_step,
          1.0e-12
      );

  const int number_of_substeps =
      std::max(
          1,
          static_cast<int>(
              std::ceil(
                  time_step /
                  stable_time_step
              )
          )
      );

  const double substep =
      time_step /
      static_cast<double>(
          number_of_substeps
      );

  std::vector<double> power(
      number_of_cells,
      0.0
  );

  std::vector<double> updated_temperature(
      number_of_cells,
      0.0
  );

  for (int substep_number = 0;
       substep_number <
       number_of_substeps;
       ++substep_number) {

    std::fill(
        power.begin(),
        power.end(),
        0.0
    );

    for (const ConductiveInterface& interface :
         interfaces) {
      const LeafGeometry& first =
          geometry[
              static_cast<std::size_t>(
                  interface.first_cell
              )
          ];

      const LeafGeometry& second =
          geometry[
              static_cast<std::size_t>(
                  interface.second_cell
              )
          ];

      const double first_temperature =
          get_cell(
              data,
              first.local_index
          ).temperature;

      const double second_temperature =
          get_cell(
              data,
              second.local_index
          ).temperature;

      const double first_conductivity =
          thermal_conductivity(
              first.material,
              first_temperature
          );

      const double second_conductivity =
          thermal_conductivity(
              second.material,
              second_temperature
          );

      const double harmonic_conductivity =
          2.0 *
          first_conductivity *
          second_conductivity /
          (
              first_conductivity +
              second_conductivity
          );

      const double interface_power =
          harmonic_conductivity *
          interface.area *
          (
              second_temperature -
              first_temperature
          ) /
          interface.centroid_distance;

      power[
          static_cast<std::size_t>(
              first.local_index
          )
      ] +=
          interface_power;

      power[
          static_cast<std::size_t>(
              second.local_index
          )
      ] -=
          interface_power;
    }

    for (const LeafGeometry& cell :
         geometry) {
      const std::size_t index =
          static_cast<std::size_t>(
              cell.local_index
          );

      const double old_temperature =
          get_cell(
              data,
              cell.local_index
          ).temperature;

      const double thermal_mass =
          material_density(
              cell.material
          ) *
          sensible_specific_heat(
              cell.material,
              old_temperature
          ) *
          cell.volume;

      updated_temperature[index] =
          old_temperature +
          substep *
          power[index] /
          thermal_mass;
    }

    for (const LeafGeometry& cell :
         geometry) {
      set_cell(
          data,
          cell.local_index,
          CellData{
              updated_temperature[
                  static_cast<std::size_t>(
                      cell.local_index
                  )
              ]
          }
      );
    }
  }

  if (stable_time_step_out !=
      nullptr) {
    *stable_time_step_out =
        stable_time_step;
  }

  return number_of_substeps;
}

static bool write_vtk(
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

int main(
    int argc,
    char** argv)
{
  int mpiret =
      sc_MPI_Init(
          &argc,
          &argv
      );

  SC_CHECK_MPI(mpiret);

  const sc_MPI_Comm communicator =
      sc_MPI_COMM_WORLD;

  sc_init(
      communicator,
      1,
      1,
      nullptr,
      SC_LP_ESSENTIAL
  );

  t8_init(
      SC_LP_PRODUCTION
  );

  int mpi_size =
      1;

  sc_MPI_Comm_size(
      communicator,
      &mpi_size
  );

  /*
   * Stage A is deliberately validated on one rank first.
   * Parallel ghost data will be added with adaptive conduction.
   */
  if (mpi_size != 1) {
    t8_global_errorf(
        "[LPBF-AMR-B] Run this validation stage with one rank:\n"
        "             mpirun -np 1 ../build/lpbf_mesh\n"
    );

    sc_finalize();

    mpiret =
        sc_MPI_Finalize();

    SC_CHECK_MPI(mpiret);

    return EXIT_FAILURE;
  }

  constexpr double ambient_temperature =
      293.15;

  constexpr double substrate_length =
      0.0040;

  constexpr double substrate_width =
      0.0015;

  constexpr double substrate_height =
      0.0008;

  constexpr double powder_layer_height =
      0.0001;

  constexpr double total_height =
      substrate_height +
      powder_layer_height;

  const std::array<double, 3> domain_size = {
      substrate_length,
      substrate_width,
      total_height
  };

  constexpr double laser_start_x =
      0.0005;

  constexpr double laser_end_x =
      0.0035;

  constexpr double laser_y =
      substrate_width /
      2.0;

  constexpr double laser_z =
      total_height;

  constexpr double total_scan_time =
      0.0060;

  constexpr int number_of_time_steps =
      120;

  constexpr double time_step =
      total_scan_time /
      static_cast<double>(
          number_of_time_steps
      );

  constexpr int output_interval =
      4;

  constexpr int initial_level =
      3;

  constexpr int maximum_level =
      6;

  constexpr double laser_radius =
      0.00030;

  constexpr double refine_radius_xy =
      1.50 *
      laser_radius;

  constexpr double coarsen_radius_xy =
      2.50 *
      laser_radius;

  constexpr double refine_depth =
      0.00018;

  constexpr double coarsen_depth =
      0.00030;

  t8_global_productionf(
      "\n"
      "[LPBF-AMR-B] Starting adaptive finite-volume thermal solver.\n"
      "[LPBF-AMR-B] Physics: moving laser plus conservative adaptive conduction.\n"
  );

  const double boundary_coordinates[24] = {
      0.0, 0.0, 0.0,
      substrate_length, 0.0, 0.0,
      0.0, substrate_width, 0.0,
      substrate_length, substrate_width, 0.0,

      0.0, 0.0, total_height,
      substrate_length, 0.0, total_height,
      0.0, substrate_width, total_height,
      substrate_length, substrate_width, total_height
  };

  t8_cmesh_t coarse_mesh =
      nullptr;

  t8_cmesh_init(
      &coarse_mesh
  );

  t8_cmesh_new_hypercube_pad(
      coarse_mesh,
      T8_ECLASS_HEX,
      communicator,
      boundary_coordinates,
      1,
      1,
      1,
      0
  );

  const t8_scheme* scheme =
      t8_scheme_new_default();

  t8_forest_t forest =
      t8_forest_new_uniform(
          coarse_mesh,
          scheme,
          initial_level,
          0,
          communicator
      );

  auto* data =
      new SimulationData{
          laser_start_x,
          laser_y,
          laser_z,
          refine_radius_xy,
          coarsen_radius_xy,
          refine_depth,
          coarsen_depth,
          initial_level,
          maximum_level,
          nullptr
      };

  data->element_data =
      sc_array_new_count(
          sizeof(CellData),
          static_cast<std::size_t>(
              t8_forest_get_local_num_leaf_elements(
                  forest
              )
          )
      );

  for (t8_locidx_t element = 0;
       element <
       t8_forest_get_local_num_leaf_elements(
           forest
       );
       ++element) {
    set_cell(
        data,
        element,
        CellData{
            ambient_temperature
        }
    );
  }

  t8_forest_set_user_data(
      forest,
      data
  );

  int output_number =
      0;

  int last_conduction_substeps =
      0;

  double last_stable_conduction_step =
      time_step;

  for (int step = 0;
       step <= number_of_time_steps;
       ++step) {

    const double current_time =
        std::min(
            static_cast<double>(
                step
            ) *
            time_step,
            total_scan_time
        );

    const double scan_fraction =
        current_time /
        total_scan_time;

    const double laser_x =
        laser_start_x +
        (
            laser_end_x -
            laser_start_x
        ) *
        scan_fraction;

    /*
     * The adaptation callback reads the requested new laser
     * position from the new forest's user data.
     */
    auto* new_data =
        new SimulationData{
            laser_x,
            laser_y,
            laser_z,
            refine_radius_xy,
            coarsen_radius_xy,
            refine_depth,
            coarsen_depth,
            initial_level,
            maximum_level,
            nullptr
        };

    /*
     * t8_forest_set_adapt consumes one source-forest reference.
     * Keep the old forest alive for t8_forest_iterate_replace.
     */
    t8_forest_ref(
        forest
    );

    t8_forest_t forest_new =
        adapt_forest(
            forest,
            new_data
        );

    new_data->element_data =
        sc_array_new_count(
            sizeof(CellData),
            static_cast<std::size_t>(
                t8_forest_get_local_num_leaf_elements(
                    forest_new
                )
            )
        );

    t8_forest_iterate_replace(
        forest_new,
        forest,
        replace_temperature
    );

    sc_array_destroy(
        data->element_data
    );

    delete data;

    t8_forest_unref(
        &forest
    );

    forest =
        forest_new;

    data =
        new_data;

    /*
     * Output the transferred state before adding this step's heat.
     */
    const bool write_output =
        step == 0 ||
        step == number_of_time_steps ||
        step % output_interval == 0;

    if (write_output) {
      if (!write_vtk(
              forest,
              data,
              output_number,
              substrate_height
          )) {
        t8_global_errorf(
            "[LPBF-AMR-B] VTK output failed.\n"
        );

        sc_array_destroy(
            data->element_data
        );

        delete data;

        t8_forest_unref(
            &forest
        );

        sc_finalize();

        mpiret =
            sc_MPI_Finalize();

        SC_CHECK_MPI(mpiret);

        return EXIT_FAILURE;
      }

      double minimum_temperature =
          get_cell(
              data,
              0
          ).temperature;

      double maximum_temperature =
          minimum_temperature;

      for (t8_locidx_t element = 1;
           element <
           t8_forest_get_local_num_leaf_elements(
               forest
           );
           ++element) {
        const double temperature =
            get_cell(
                data,
                element
            ).temperature;

        minimum_temperature =
            std::min(
                minimum_temperature,
                temperature
            );

        maximum_temperature =
            std::max(
                maximum_temperature,
                temperature
            );
      }

      t8_global_productionf(
          "[LPBF-AMR-B] Output %02d: "
          "step=%d, "
          "time=%.6f ms, "
          "laser_x=%.4f mm, "
          "leaves=%"
          T8_GLOIDX_FORMAT
          ", T=[%.2f, %.2f] K, "
          "conduction_substeps=%d, "
          "dt_cond=%.6f us\n",
          output_number,
          step,
          current_time * 1000.0,
          laser_x * 1000.0,
          t8_forest_get_global_num_leaf_elements(
              forest
          ),
          minimum_temperature,
          maximum_temperature,
          last_conduction_substeps,
          last_stable_conduction_step *
              1.0e6
      );

      ++output_number;
    }

    if (step ==
        number_of_time_steps) {
      break;
    }

    apply_laser_heating(
        forest,
        data,
        time_step,
        substrate_height
    );

    last_conduction_substeps =
        apply_adaptive_conduction(
            forest,
            scheme,
            data,
            time_step,
            maximum_level,
            domain_size,
            substrate_height,
            &last_stable_conduction_step
        );
  }

  sc_array_destroy(
      data->element_data
  );

  delete data;

  t8_forest_unref(
      &forest
  );

  t8_global_productionf(
      "[LPBF-AMR-B] Finished successfully.\n"
  );

  sc_finalize();

  mpiret =
      sc_MPI_Finalize();

  SC_CHECK_MPI(mpiret);

  return EXIT_SUCCESS;
}
