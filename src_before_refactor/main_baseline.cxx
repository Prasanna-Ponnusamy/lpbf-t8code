#include <t8.h>

#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh_examples.h>

#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_geometrical.h>
#include <t8_forest/t8_forest_io.h>

#include <t8_schemes/t8_default/t8_default.hxx>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

/*
 * Convert structured-grid coordinates i,j,k to one linear index.
 */
static std::size_t grid_index(
    const int i,
    const int j,
    const int k,
    const int nx,
    const int ny)
{
  return static_cast<std::size_t>(
      i + nx * (j + ny * k)
  );
}

/*
 * Illustrative temperature-dependent thermal conductivity.
 *
 * This is not yet a material-specific experimental model.
 */
static double thermal_conductivity(
    const double temperature)
{
  constexpr double reference_temperature = 293.15;

  const double conductivity =
      20.0 -
      0.008 *
      (temperature - reference_temperature);

  return std::clamp(
      conductivity,
      10.0,
      25.0
  );
}

/*
 * Sensible heat capacity, excluding latent heat.
 */
static double sensible_specific_heat(
    const double temperature)
{
  constexpr double reference_temperature = 293.15;

  const double heat_capacity =
      600.0 +
      0.15 *
      (temperature - reference_temperature);

  return std::clamp(
      heat_capacity,
      600.0,
      1000.0
  );
}

/*
 * Apparent heat capacity including latent heat.
 *
 * The latent heat is distributed uniformly over the interval
 * between the solidus and liquidus temperatures.
 */
static double effective_specific_heat(
    const double temperature)
{
  constexpr double solidus_temperature = 1673.15;
  constexpr double liquidus_temperature = 1723.15;
  constexpr double latent_heat_of_fusion = 270000.0;

  double heat_capacity =
      sensible_specific_heat(
          temperature
      );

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

/*
 * Liquid fraction:
 *
 * 0 = fully solid
 * 1 = fully liquid
 */
static double liquid_fraction(
    const double temperature)
{
  constexpr double solidus_temperature = 1673.15;
  constexpr double liquidus_temperature = 1723.15;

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

/*
 * Harmonic average of two conductivities.
 *
 * Used to calculate conductivity at a cell face.
 */
static double harmonic_average(
    const double value_a,
    const double value_b)
{
  const double denominator =
      value_a + value_b;

  if (denominator <= 0.0) {
    return 0.0;
  }

  return
      2.0 *
      value_a *
      value_b /
      denominator;
}

int main(int argc, char** argv)
{
  /*
   * ============================================================
   * 1. Initialize MPI, libsc, and t8code
   * ============================================================
   */

  int mpiret =
      sc_MPI_Init(
          &argc,
          &argv
      );

  SC_CHECK_MPI(mpiret);

  sc_init(
      sc_MPI_COMM_WORLD,
      1,
      1,
      nullptr,
      SC_LP_ESSENTIAL
  );

  t8_init(
      SC_LP_PRODUCTION
  );

  const sc_MPI_Comm communicator =
      sc_MPI_COMM_WORLD;

  int mpi_rank = 0;
  int mpi_size = 1;

  sc_MPI_Comm_rank(
      communicator,
      &mpi_rank
  );

  sc_MPI_Comm_size(
      communicator,
      &mpi_size
  );

  /*
   * The current structured-grid finite-volume implementation
   * assumes that all cells are stored on one MPI rank.
   */
  if (mpi_size != 1) {
    t8_global_errorf(
        "[LPBF] This version must be run using one MPI rank:\n"
        "       mpirun -np 1 ../build/lpbf_mesh\n"
    );

    sc_finalize();

    mpiret =
        sc_MPI_Finalize();

    SC_CHECK_MPI(mpiret);

    return EXIT_FAILURE;
  }

  t8_global_productionf(
      "\n"
      "[LPBF] Starting LPBF simulation with phase change.\n"
  );

  /*
   * ============================================================
   * 2. Geometry
   * ============================================================
   */

  constexpr double pi =
      3.14159265358979323846;

  constexpr double substrate_length =
      0.0040;

  constexpr double substrate_width =
      0.0015;

  constexpr double substrate_height =
      0.0008;

  /*
   * Uniform level-4 mesh:
   *
   * 16 x 16 x 16 = 4096 cells
   */
  constexpr int refinement_level =
      4;

  constexpr int nx =
      1 << refinement_level;

  constexpr int ny =
      1 << refinement_level;

  constexpr int nz =
      1 << refinement_level;

  constexpr int expected_number_of_elements =
      nx * ny * nz;

  constexpr double dx =
      substrate_length /
      static_cast<double>(nx);

  constexpr double dy =
      substrate_width /
      static_cast<double>(ny);

  constexpr double dz =
      substrate_height /
      static_cast<double>(nz);

  constexpr double cell_volume =
      dx * dy * dz;

  constexpr double face_area_x =
      dy * dz;

  constexpr double face_area_y =
      dx * dz;

  constexpr double face_area_z =
      dx * dy;

  /*
   * ============================================================
   * 3. Material and phase-change properties
   * ============================================================
   */

  constexpr double density =
      7800.0;

  constexpr double ambient_temperature =
      293.15;

  constexpr double solidus_temperature =
      1673.15;

  constexpr double liquidus_temperature =
      1723.15;

  constexpr double latent_heat_of_fusion =
      270000.0;

  /*
   * Conservative values used only to calculate a safe
   * explicit time step.
   */
  constexpr double maximum_conductivity =
      25.0;

  constexpr double minimum_effective_specific_heat =
      600.0;

  constexpr double maximum_diffusivity =
      maximum_conductivity /
      (
          density *
          minimum_effective_specific_heat
      );

  /*
   * ============================================================
   * 4. Laser parameters
   * ============================================================
   */

  constexpr double laser_power =
      150.0;

  constexpr double absorptivity =
      0.35;

  constexpr double absorbed_laser_power =
      absorptivity *
      laser_power;

  constexpr double laser_radius =
      0.00030;

  constexpr double penetration_depth =
      0.00015;

  constexpr double laser_start_x =
      0.0005;

  constexpr double laser_end_x =
      0.0035;

  constexpr double laser_y =
      substrate_width / 2.0;

  constexpr double laser_z =
      substrate_height;

  constexpr double laser_speed =
      0.5;

  constexpr double maximum_volumetric_heat_source =
      2.0 *
      absorbed_laser_power /
      (
          pi *
          laser_radius *
          laser_radius *
          penetration_depth
      );

  /*
   * ============================================================
   * 5. Time step
   * ============================================================
   */

  constexpr double inverse_spacing_sum =
      1.0 / (dx * dx) +
      1.0 / (dy * dy) +
      1.0 / (dz * dz);

  constexpr double maximum_stable_time_step =
      1.0 /
      (
          2.0 *
          maximum_diffusivity *
          inverse_spacing_sum
      );

  /*
   * Safety factor for explicit Euler.
   */
  constexpr double time_step =
      0.45 *
      maximum_stable_time_step;

  constexpr double total_scan_time =
      (
          laser_end_x -
          laser_start_x
      ) /
      laser_speed;

  const int number_of_time_steps =
      static_cast<int>(
          std::ceil(
              total_scan_time /
              time_step
          )
      );

  const int output_interval =
      std::max(
          1,
          number_of_time_steps / 25
      );

  /*
   * ============================================================
   * 6. Print model parameters
   * ============================================================
   */

  t8_global_productionf(
      "[LPBF] Substrate: %.3f x %.3f x %.3f mm\n",
      substrate_length * 1000.0,
      substrate_width * 1000.0,
      substrate_height * 1000.0
  );

  t8_global_productionf(
      "[LPBF] Mesh: %d x %d x %d = %d cells\n",
      nx,
      ny,
      nz,
      expected_number_of_elements
  );

  t8_global_productionf(
      "[LPBF] Cell size: %.6f x %.6f x %.6f mm\n",
      dx * 1000.0,
      dy * 1000.0,
      dz * 1000.0
  );

  t8_global_productionf(
      "[LPBF] Density: %.2f kg/m^3\n",
      density
  );

  t8_global_productionf(
      "[LPBF] k at ambient temperature: %.3f W/(m K)\n",
      thermal_conductivity(
          ambient_temperature
      )
  );

  t8_global_productionf(
      "[LPBF] Sensible cp at ambient temperature: %.3f J/(kg K)\n",
      sensible_specific_heat(
          ambient_temperature
      )
  );

  t8_global_productionf(
      "[LPBF] Solidus temperature: %.2f K\n",
      solidus_temperature
  );

  t8_global_productionf(
      "[LPBF] Liquidus temperature: %.2f K\n",
      liquidus_temperature
  );

  t8_global_productionf(
      "[LPBF] Latent heat: %.2f J/kg\n",
      latent_heat_of_fusion
  );

  t8_global_productionf(
      "[LPBF] Laser power: %.2f W\n",
      laser_power
  );

  t8_global_productionf(
      "[LPBF] Absorbed laser power: %.2f W\n",
      absorbed_laser_power
  );

  t8_global_productionf(
      "[LPBF] Maximum volumetric source: %.6e W/m^3\n",
      maximum_volumetric_heat_source
  );

  t8_global_productionf(
      "[LPBF] Laser speed: %.2f mm/s\n",
      laser_speed * 1000.0
  );

  t8_global_productionf(
      "[LPBF] Explicit stability limit: %.6f ms\n",
      maximum_stable_time_step * 1000.0
  );

  t8_global_productionf(
      "[LPBF] Time step: %.6f ms\n",
      time_step * 1000.0
  );

  t8_global_productionf(
      "[LPBF] Number of time steps: %d\n",
      number_of_time_steps
  );

  /*
   * ============================================================
   * 7. Create coarse mesh
   * ============================================================
   */

  const double boundary_coordinates[24] = {
      0.0, 0.0, 0.0,
      substrate_length, 0.0, 0.0,
      0.0, substrate_width, 0.0,
      substrate_length, substrate_width, 0.0,

      0.0, 0.0, substrate_height,
      substrate_length, 0.0, substrate_height,
      0.0, substrate_width, substrate_height,
      substrate_length, substrate_width, substrate_height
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

  /*
   * ============================================================
   * 8. Create uniform t8code forest
   * ============================================================
   */

  const t8_scheme* scheme =
      t8_scheme_new_default();

  t8_forest_t forest =
      t8_forest_new_uniform(
          coarse_mesh,
          scheme,
          refinement_level,
          0,
          communicator
      );

  if (forest == nullptr) {
    t8_global_errorf(
        "[LPBF] Could not create forest.\n"
    );

    sc_finalize();

    mpiret =
        sc_MPI_Finalize();

    SC_CHECK_MPI(mpiret);

    return EXIT_FAILURE;
  }

  const t8_locidx_t number_of_local_elements =
      t8_forest_get_local_num_leaf_elements(
          forest
      );

  const t8_gloidx_t number_of_global_elements =
      t8_forest_get_global_num_leaf_elements(
          forest
      );

  if (number_of_local_elements !=
      expected_number_of_elements) {

    t8_global_errorf(
        "[LPBF] Expected %d cells but found %d.\n",
        expected_number_of_elements,
        static_cast<int>(
            number_of_local_elements
        )
    );

    t8_forest_unref(
        &forest
    );

    sc_finalize();

    mpiret =
        sc_MPI_Finalize();

    SC_CHECK_MPI(mpiret);

    return EXIT_FAILURE;
  }

  t8_global_productionf(
      "[LPBF] Forest elements: %"
      T8_GLOIDX_FORMAT
      "\n",
      number_of_global_elements
  );

  const std::size_t number_of_cells =
      static_cast<std::size_t>(
          number_of_local_elements
      );

  /*
   * ============================================================
   * 9. Obtain t8code cell centroids
   * ============================================================
   */

  std::vector<double> t8_centroid_x(
      number_of_cells,
      0.0
  );

  std::vector<double> t8_centroid_y(
      number_of_cells,
      0.0
  );

  std::vector<double> t8_centroid_z(
      number_of_cells,
      0.0
  );

  const t8_locidx_t number_of_local_trees =
      t8_forest_get_num_local_trees(
          forest
      );

  t8_locidx_t element_counter =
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
         ++tree_element) {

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
              element_counter
          );

      t8_centroid_x[index] =
          centroid[0];

      t8_centroid_y[index] =
          centroid[1];

      t8_centroid_z[index] =
          centroid[2];

      ++element_counter;
    }
  }

  /*
   * ============================================================
   * 10. Map structured order to t8code element order
   * ============================================================
   */

  std::vector<std::size_t> structured_to_t8(
      number_of_cells,
      0
  );

  std::vector<bool> structured_index_found(
      number_of_cells,
      false
  );

  for (std::size_t t8_index = 0;
       t8_index < number_of_cells;
       ++t8_index) {

    const int i =
        std::clamp(
            static_cast<int>(
                std::floor(
                    t8_centroid_x[t8_index] /
                    dx
                )
            ),
            0,
            nx - 1
        );

    const int j =
        std::clamp(
            static_cast<int>(
                std::floor(
                    t8_centroid_y[t8_index] /
                    dy
                )
            ),
            0,
            ny - 1
        );

    const int k =
        std::clamp(
            static_cast<int>(
                std::floor(
                    t8_centroid_z[t8_index] /
                    dz
                )
            ),
            0,
            nz - 1
        );

    const std::size_t structured_index =
        grid_index(
            i,
            j,
            k,
            nx,
            ny
        );

    if (structured_index_found[
            structured_index
        ]) {

      t8_global_errorf(
          "[LPBF] Duplicate structured-grid index.\n"
      );

      t8_forest_unref(
          &forest
      );

      sc_finalize();

      mpiret =
          sc_MPI_Finalize();

      SC_CHECK_MPI(mpiret);

      return EXIT_FAILURE;
    }

    structured_index_found[
        structured_index
    ] = true;

    structured_to_t8[
        structured_index
    ] = t8_index;
  }

  for (std::size_t index = 0;
       index < number_of_cells;
       ++index) {

    if (!structured_index_found[index]) {
      t8_global_errorf(
          "[LPBF] Missing structured-grid cell.\n"
      );

      t8_forest_unref(
          &forest
      );

      sc_finalize();

      mpiret =
          sc_MPI_Finalize();

      SC_CHECK_MPI(mpiret);

      return EXIT_FAILURE;
    }
  }

  /*
   * ============================================================
   * 11. Solution arrays in structured-grid ordering
   * ============================================================
   */

  std::vector<double> temperature(
      number_of_cells,
      ambient_temperature
  );

  std::vector<double> new_temperature(
      number_of_cells,
      ambient_temperature
  );

  std::vector<double> conductivity(
      number_of_cells,
      thermal_conductivity(
          ambient_temperature
      )
  );

  std::vector<double> heat_capacity(
      number_of_cells,
      effective_specific_heat(
          ambient_temperature
      )
  );

  std::vector<double> phase_fraction(
      number_of_cells,
      0.0
  );

  std::vector<double> laser_profile(
      number_of_cells,
      0.0
  );

  std::vector<double> volumetric_heat_source(
      number_of_cells,
      0.0
  );

  std::vector<double> heating_rate(
      number_of_cells,
      0.0
  );

  std::vector<double> conduction_rate(
      number_of_cells,
      0.0
  );

  /*
   * VTK arrays in t8code element ordering.
   */
  std::vector<double> vtk_temperature(
      number_of_cells,
      0.0
  );

  std::vector<double> vtk_conductivity(
      number_of_cells,
      0.0
  );

  std::vector<double> vtk_heat_capacity(
      number_of_cells,
      0.0
  );

  std::vector<double> vtk_liquid_fraction(
      number_of_cells,
      0.0
  );

  std::vector<double> vtk_laser_profile(
      number_of_cells,
      0.0
  );

  std::vector<double> vtk_volumetric_heat_source(
      number_of_cells,
      0.0
  );

  std::vector<double> vtk_heating_rate(
      number_of_cells,
      0.0
  );

  std::vector<double> vtk_conduction_rate(
      number_of_cells,
      0.0
  );

  /*
   * ============================================================
   * 12. Time loop
   * ============================================================
   */

  int output_number =
      0;

  for (int step = 0;
       step <= number_of_time_steps;
       ++step) {

    const double current_time =
        std::min(
            static_cast<double>(step) *
                time_step,
            total_scan_time
        );

    const double laser_x =
        std::min(
            laser_start_x +
                laser_speed *
                current_time,
            laser_end_x
        );

    /*
     * Update local material properties and liquid fraction.
     */
    for (std::size_t index = 0;
         index < number_of_cells;
         ++index) {

      conductivity[index] =
          thermal_conductivity(
              temperature[index]
          );

      heat_capacity[index] =
          effective_specific_heat(
              temperature[index]
          );

      phase_fraction[index] =
          liquid_fraction(
              temperature[index]
          );
    }

    double numerically_deposited_power =
        0.0;

    /*
     * ----------------------------------------------------------
     * Calculate conduction and laser heating
     * ----------------------------------------------------------
     */

    for (int k = 0;
         k < nz;
         ++k) {

      for (int j = 0;
           j < ny;
           ++j) {

        for (int i = 0;
             i < nx;
             ++i) {

          const std::size_t centre =
              grid_index(
                  i,
                  j,
                  k,
                  nx,
                  ny
              );

          const double cell_x =
              (
                  static_cast<double>(i) +
                  0.5
              ) *
              dx;

          const double cell_y =
              (
                  static_cast<double>(j) +
                  0.5
              ) *
              dy;

          const double cell_z =
              (
                  static_cast<double>(k) +
                  0.5
              ) *
              dz;

          const double centre_temperature =
              temperature[centre];

          const double centre_conductivity =
              conductivity[centre];

          /*
           * Net conductive power entering this cell.
           *
           * Boundary faces are currently insulated because no
           * flux is added when a neighbour does not exist.
           */
          double net_conductive_power =
              0.0;

          if (i > 0) {
            const std::size_t neighbour =
                grid_index(
                    i - 1,
                    j,
                    k,
                    nx,
                    ny
                );

            const double face_conductivity =
                harmonic_average(
                    centre_conductivity,
                    conductivity[neighbour]
                );

            net_conductive_power +=
                face_conductivity *
                face_area_x *
                (
                    temperature[neighbour] -
                    centre_temperature
                ) /
                dx;
          }

          if (i < nx - 1) {
            const std::size_t neighbour =
                grid_index(
                    i + 1,
                    j,
                    k,
                    nx,
                    ny
                );

            const double face_conductivity =
                harmonic_average(
                    centre_conductivity,
                    conductivity[neighbour]
                );

            net_conductive_power +=
                face_conductivity *
                face_area_x *
                (
                    temperature[neighbour] -
                    centre_temperature
                ) /
                dx;
          }

          if (j > 0) {
            const std::size_t neighbour =
                grid_index(
                    i,
                    j - 1,
                    k,
                    nx,
                    ny
                );

            const double face_conductivity =
                harmonic_average(
                    centre_conductivity,
                    conductivity[neighbour]
                );

            net_conductive_power +=
                face_conductivity *
                face_area_y *
                (
                    temperature[neighbour] -
                    centre_temperature
                ) /
                dy;
          }

          if (j < ny - 1) {
            const std::size_t neighbour =
                grid_index(
                    i,
                    j + 1,
                    k,
                    nx,
                    ny
                );

            const double face_conductivity =
                harmonic_average(
                    centre_conductivity,
                    conductivity[neighbour]
                );

            net_conductive_power +=
                face_conductivity *
                face_area_y *
                (
                    temperature[neighbour] -
                    centre_temperature
                ) /
                dy;
          }

          if (k > 0) {
            const std::size_t neighbour =
                grid_index(
                    i,
                    j,
                    k - 1,
                    nx,
                    ny
                );

            const double face_conductivity =
                harmonic_average(
                    centre_conductivity,
                    conductivity[neighbour]
                );

            net_conductive_power +=
                face_conductivity *
                face_area_z *
                (
                    temperature[neighbour] -
                    centre_temperature
                ) /
                dz;
          }

          if (k < nz - 1) {
            const std::size_t neighbour =
                grid_index(
                    i,
                    j,
                    k + 1,
                    nx,
                    ny
                );

            const double face_conductivity =
                harmonic_average(
                    centre_conductivity,
                    conductivity[neighbour]
                );

            net_conductive_power +=
                face_conductivity *
                face_area_z *
                (
                    temperature[neighbour] -
                    centre_temperature
                ) /
                dz;
          }

          /*
           * Convert conductive power to K/s.
           */
          conduction_rate[centre] =
              net_conductive_power /
              (
                  density *
                  heat_capacity[centre] *
                  cell_volume
              );

          /*
           * Gaussian laser profile in x-y and exponential
           * absorption with depth.
           */
          const double laser_dx =
              cell_x -
              laser_x;

          const double laser_dy =
              cell_y -
              laser_y;

          const double radial_distance_squared =
              laser_dx *
              laser_dx +
              laser_dy *
              laser_dy;

          const double depth =
              std::max(
                  0.0,
                  laser_z -
                  cell_z
              );

          const double radial_profile =
              std::exp(
                  -2.0 *
                  radial_distance_squared /
                  (
                      laser_radius *
                      laser_radius
                  )
              );

          const double depth_profile =
              std::exp(
                  -depth /
                  penetration_depth
              );

          laser_profile[centre] =
              radial_profile *
              depth_profile;

          volumetric_heat_source[centre] =
              maximum_volumetric_heat_source *
              laser_profile[centre];

          heating_rate[centre] =
              volumetric_heat_source[centre] /
              (
                  density *
                  heat_capacity[centre]
              );

          numerically_deposited_power +=
              volumetric_heat_source[centre] *
              cell_volume;
        }
      }
    }

    /*
     * ----------------------------------------------------------
     * Output current solution before performing the next update
     * ----------------------------------------------------------
     */

    const bool write_output =
        step == 0 ||
        step == number_of_time_steps ||
        step % output_interval == 0;

    if (write_output) {

      double minimum_temperature =
          temperature.front();

      double maximum_temperature =
          temperature.front();

      double minimum_conductivity =
          conductivity.front();

      double maximum_conductivity_value =
          conductivity.front();

      double minimum_heat_capacity_value =
          heat_capacity.front();

      double maximum_heat_capacity_value =
          heat_capacity.front();

      double maximum_liquid_fraction =
          phase_fraction.front();

      int number_of_partially_or_fully_molten_cells =
          0;

      int number_of_fully_liquid_cells =
          0;

      for (std::size_t structured_index = 0;
           structured_index < number_of_cells;
           ++structured_index) {

        const std::size_t t8_index =
            structured_to_t8[
                structured_index
            ];

        vtk_temperature[t8_index] =
            temperature[
                structured_index
            ];

        vtk_conductivity[t8_index] =
            conductivity[
                structured_index
            ];

        vtk_heat_capacity[t8_index] =
            heat_capacity[
                structured_index
            ];

        vtk_liquid_fraction[t8_index] =
            phase_fraction[
                structured_index
            ];

        vtk_laser_profile[t8_index] =
            laser_profile[
                structured_index
            ];

        vtk_volumetric_heat_source[t8_index] =
            volumetric_heat_source[
                structured_index
            ];

        vtk_heating_rate[t8_index] =
            heating_rate[
                structured_index
            ];

        vtk_conduction_rate[t8_index] =
            conduction_rate[
                structured_index
            ];

        minimum_temperature =
            std::min(
                minimum_temperature,
                temperature[
                    structured_index
                ]
            );

        maximum_temperature =
            std::max(
                maximum_temperature,
                temperature[
                    structured_index
                ]
            );

        minimum_conductivity =
            std::min(
                minimum_conductivity,
                conductivity[
                    structured_index
                ]
            );

        maximum_conductivity_value =
            std::max(
                maximum_conductivity_value,
                conductivity[
                    structured_index
                ]
            );

        minimum_heat_capacity_value =
            std::min(
                minimum_heat_capacity_value,
                heat_capacity[
                    structured_index
                ]
            );

        maximum_heat_capacity_value =
            std::max(
                maximum_heat_capacity_value,
                heat_capacity[
                    structured_index
                ]
            );

        maximum_liquid_fraction =
            std::max(
                maximum_liquid_fraction,
                phase_fraction[
                    structured_index
                ]
            );

        if (phase_fraction[structured_index] > 0.0) {
          ++number_of_partially_or_fully_molten_cells;
        }

        if (phase_fraction[structured_index] >= 1.0) {
          ++number_of_fully_liquid_cells;
        }
      }

      constexpr int number_of_fields =
          8;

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
          vtk_temperature.data();

      fields[1].type =
          T8_VTK_SCALAR;

      std::strcpy(
          fields[1].description,
          "conductivity_W_per_mK"
      );

      fields[1].data =
          vtk_conductivity.data();

      fields[2].type =
          T8_VTK_SCALAR;

      std::strcpy(
          fields[2].description,
          "effective_specific_heat_J_per_kgK"
      );

      fields[2].data =
          vtk_heat_capacity.data();

      fields[3].type =
          T8_VTK_SCALAR;

      std::strcpy(
          fields[3].description,
          "liquid_fraction"
      );

      fields[3].data =
          vtk_liquid_fraction.data();

      fields[4].type =
          T8_VTK_SCALAR;

      std::strcpy(
          fields[4].description,
          "laser_profile"
      );

      fields[4].data =
          vtk_laser_profile.data();

      fields[5].type =
          T8_VTK_SCALAR;

      std::strcpy(
          fields[5].description,
          "volumetric_source_W_per_m3"
      );

      fields[5].data =
          vtk_volumetric_heat_source.data();

      fields[6].type =
          T8_VTK_SCALAR;

      std::strcpy(
          fields[6].description,
          "heating_rate_K_per_s"
      );

      fields[6].data =
          vtk_heating_rate.data();

      fields[7].type =
          T8_VTK_SCALAR;

      std::strcpy(
          fields[7].description,
          "conduction_rate_K_per_s"
      );

      fields[7].data =
          vtk_conduction_rate.data();

      char vtk_prefix[256];

      std::snprintf(
          vtk_prefix,
          sizeof(vtk_prefix),
          "lpbf_phase_change_%04d",
          output_number
      );

      const int vtk_success =
          t8_forest_write_vtk_ext(
              forest,
              vtk_prefix,
              1,
              1,
              1,
              1,
              0,
              0,
              0,
              number_of_fields,
              fields
          );

      if (!vtk_success) {
        t8_global_errorf(
            "[LPBF] VTK output failed.\n"
        );

        t8_forest_unref(
            &forest
        );

        sc_finalize();

        mpiret =
            sc_MPI_Finalize();

        SC_CHECK_MPI(mpiret);

        return EXIT_FAILURE;
      }

      t8_global_productionf(
          "[LPBF] Output %02d: "
          "step=%d, "
          "time=%.6f ms, "
          "laser_x=%.4f mm, "
          "T=[%.2f, %.2f] K, "
          "k=[%.3f, %.3f] W/(m K), "
          "cp_eff=[%.2f, %.2f] J/(kg K), "
          "fl_max=%.4f, "
          "molten_cells=%d, "
          "liquid_cells=%d, "
          "Pmesh=%.4f W (%.2f%%)\n",
          output_number,
          step,
          current_time * 1000.0,
          laser_x * 1000.0,
          minimum_temperature,
          maximum_temperature,
          minimum_conductivity,
          maximum_conductivity_value,
          minimum_heat_capacity_value,
          maximum_heat_capacity_value,
          maximum_liquid_fraction,
          number_of_partially_or_fully_molten_cells,
          number_of_fully_liquid_cells,
          numerically_deposited_power,
          100.0 *
              numerically_deposited_power /
              absorbed_laser_power
      );

      ++output_number;
    }

    if (step ==
        number_of_time_steps) {
      break;
    }

    /*
     * ----------------------------------------------------------
     * Explicit Euler temperature update
     * ----------------------------------------------------------
     */

    for (std::size_t index = 0;
         index < number_of_cells;
         ++index) {

      new_temperature[index] =
          temperature[index] +
          time_step *
          (
              conduction_rate[index] +
              heating_rate[index]
          );

      /*
       * With insulated boundaries and positive laser heating,
       * temperatures should not fall below the initial value.
       */
      new_temperature[index] =
          std::max(
              ambient_temperature,
              new_temperature[index]
          );
    }

    temperature.swap(
        new_temperature
    );
  }

  /*
   * ============================================================
   * 13. Clean up
   * ============================================================
   */

  t8_forest_unref(
      &forest
  );

  t8_global_productionf(
      "[LPBF] Finished phase-change simulation.\n"
  );

  sc_finalize();

  mpiret =
      sc_MPI_Finalize();

  SC_CHECK_MPI(mpiret);

  return EXIT_SUCCESS;
}