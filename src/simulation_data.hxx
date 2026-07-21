#pragma once

#include <t8.h>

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

enum class MaterialType
{
  Substrate = 0,
  Powder = 1
};
