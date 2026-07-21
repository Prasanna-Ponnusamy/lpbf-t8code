#ifndef LPBF_LASER_HXX
#define LPBF_LASER_HXX

namespace lpbf
{

struct LaserParameters
{
  double power;
  double absorptivity;
  double radius;
  double penetration_depth;

  double start_x;
  double end_x;
  double y;
  double surface_z;

  double speed;
};

struct LaserSource
{
  double x;
  double profile;
  double volumetric_heat_source;
};

/*
 * Absorbed laser power:
 *
 * P_absorbed = absorptivity * laser power
 */
double absorbed_power(
    const LaserParameters& laser);

/*
 * Scan duration from start_x to end_x.
 */
double scan_time(
    const LaserParameters& laser);

/*
 * Laser x-position at a given time.
 */
double laser_position_x(
    const LaserParameters& laser,
    double time);

/*
 * Maximum volumetric source coefficient.
 */
double maximum_volumetric_source(
    const LaserParameters& laser);

/*
 * Evaluate the moving Gaussian heat source at a cell centre.
 */
LaserSource evaluate_laser_source(
    const LaserParameters& laser,
    double time,
    double cell_x,
    double cell_y,
    double cell_z);

} // namespace lpbf

#endif