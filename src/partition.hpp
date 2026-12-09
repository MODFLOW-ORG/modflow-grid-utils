// A balanced split of layers into submodels, by METIS.

#ifndef MGU_PARTITION_HPP
#define MGU_PARTITION_HPP

#include <vector>

#include "connections.hpp"
#include "layers.hpp"

namespace mgu
{

// Whether the library was built with METIS.
bool has_metis();

// The largest of METIS's integers, which bounds the sum of the edge weights,
// or 0 without METIS.
long long metis_integer_max();

// The submodel of each cell, numbered from 0, that splits the layers into
// count submodels of about the same number of active cells, cutting few
// connections, by METIS, each group of cells in together in one submodel and
// a connection costlier to cut the larger its cells' weights (default 1).
// Throws Error if the library was built without METIS, count is not from 1
// to the cell count, a group holds more than a submodel, METIS fails, or it
// leaves a submodel empty.
std::vector<int> balanced_submodels(const Connections & connections, const Layers & layers,
                                    int count, const std::vector<std::vector<int>> & together = {},
                                    const std::vector<int> & weights = {});

} // namespace mgu

#endif
