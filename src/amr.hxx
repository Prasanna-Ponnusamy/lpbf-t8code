#pragma once

#include "simulation_data.hxx"

#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_iterate.h>

CellData get_cell(
    const SimulationData* data,
    t8_locidx_t local_element);

void set_cell(
    SimulationData* data,
    t8_locidx_t local_element,
    const CellData& value);

t8_forest_t adapt_forest(
    t8_forest_t forest_from,
    SimulationData* new_data);

void replace_temperature(
    t8_forest_t forest_old,
    t8_forest_t forest_new,
    t8_locidx_t which_tree,
    t8_eclass_t tree_class,
    const t8_scheme* scheme,
    int refine,
    int num_outgoing,
    t8_locidx_t first_outgoing,
    int num_incoming,
    t8_locidx_t first_incoming);
