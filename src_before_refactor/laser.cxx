#include "laser.hxx"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace lpbf
{

namespace
{

constexpr double pi =
    3.14159265358979323846;

void validate_laser(
    const LaserParameters& laser)
{
  if (laser.power < 0.0) {
    throw std::invalid_argument(
        "Laser power cannot be negative."
    );
  }

  if (laser.absorptivity < 0.0 ||
      laser.absorptivity > 1.0) {

    throw std::invalid_argument(
        "Laser absorptivity must be between 0 and 1."
    );
  }

  if (laser.radius <= 0.0) {
    throw std::invalid_argument(
        "Laser radius must be positive."
    );
  }

  if (laser.penetration_depth <= 0.0) {
    throw std::invalid_argument(
        "Laser penetration depth must be positive."
    );
  }

  if (laser.speed <= 0.0) {
    throw std::invalid_argument(
        "Laser speed must be positive."
    );
  }

  if (laser.end_x < laser.start_x) {
    throw std::invalid_argument(
        "Laser end position must not be smaller than "
        "the start position."
    );
  }
}

} // namespace

double absorbed_power(
    const LaserParameters& laser)
{
  validate_laser(laser);

  return
      laser.absorptivity *
      laser.power;
}

double scan_time(
    const LaserParameters& laser)
{
  validate_laser(laser);

  return
      (
          laser.end_x -
          laser.start_x
      ) /
      laser.speed;
}

double laser_position_x(
    const LaserParameters& laser,
    const double time)
{
  validate_laser(laser);

  const double nonnegative_time =
      std::max(
          0.0,
          time
      );

  return std::min(
      laser.start_x +
          laser.speed *
          nonnegative_time,
      laser.end_x
  );
}

double maximum_volumetric_source(
    const LaserParameters& laser)
{
  validate_laser(laser);

  return
      2.0 *
      absorbed_power(laser) /
      (
          pi *
          laser.radius *
          laser.radius *
          laser.penetration_depth
      );
}

LaserSource evaluate_laser_source(
    const LaserParameters& laser,
    const double time,
    const double cell_x,
    const double cell_y,
    const double cell_z)
{
  validate_laser(laser);

  const double laser_x =
      laser_position_x(
          laser,
          time
      );

  const double difference_x =
      cell_x -
      laser_x;

  const double difference_y =
      cell_y -
      laser.y;

  const double radial_distance_squared =
      difference_x *
      difference_x +
      difference_y *
      difference_y;

  const double depth =
      std::max(
          0.0,
          laser.surface_z -
          cell_z
      );

  const double radial_profile =
      std::exp(
          -2.0 *
          radial_distance_squared /
          (
              laser.radius *
              laser.radius
          )
      );

  const double depth_profile =
      std::exp(
          -depth /
          laser.penetration_depth
      );

  LaserSource source{};

  source.x =
      laser_x;

  source.profile =
      radial_profile *
      depth_profile;

  source.volumetric_heat_source =
      maximum_volumetric_source(laser) *
      source.profile;

  return source;
}

} // namespace lpbf