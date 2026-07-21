#include "amr.hxx"
#include "conduction.hxx"
#include "laser.hxx"
#include "simulation_data.hxx"
#include "vtk_output.hxx"

#include <t8.h>

#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh_examples.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_schemes/t8_default/t8_default.hxx>

#include <algorithm>
#include <array>
#include <cstdlib>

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
