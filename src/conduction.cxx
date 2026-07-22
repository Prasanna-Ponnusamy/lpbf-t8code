#include "conduction.hxx"

#include "amr.hxx"
#include "material.hxx"

#include <t8_forest/t8_forest_geometrical.h>
#include <t8_schemes/t8_default/t8_default.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <unordered_map>
#include <vector>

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

int apply_adaptive_conduction(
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

const double density =
    material_density(
        cell.material
    );

/*
 * Convert old temperature to specific enthalpy.
 */
const double old_specific_enthalpy =
    sensible_specific_enthalpy(
        cell.material,
        old_temperature
    );

/*
 * Conductive energy received by this cell.
 *
 * power  : W
 * power*dt : J
 *
 * Divide by mass to obtain J/kg.
 */
const double specific_enthalpy_increment =
    (
        power[index] *
        substep
    ) /
    (
        density *
        cell.volume
    );

const double new_specific_enthalpy =
    old_specific_enthalpy +
    specific_enthalpy_increment;

/*
 * Convert back to temperature.
 */
updated_temperature[index] =
    temperature_from_specific_enthalpy(
        cell.material,
        new_specific_enthalpy
    );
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

