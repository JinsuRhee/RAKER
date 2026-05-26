#pragma once
#include "global.h"

cell::CellArr read_cell(raker::Settings &vh);

cell::CellArr get_cell(raker::Settings &vh);
cell::CellArr get_cell_ramorg(raker::Settings &vh);
cell::CellArr get_cell_ramhdf(raker::Settings &vh);

std::int32_t get_totcell(raker::Settings &vh);
std::int32_t get_totcell_ramorg(raker::Settings &vh);
std::int32_t get_totcell_ramhdf(raker::Settings &vh);
