// A balanced split of layers into submodels, by METIS.

#ifndef TRIANGLE_UTILS_PARTITION_HPP
#define TRIANGLE_UTILS_PARTITION_HPP

#include <vector>

#include "connections.hpp"
#include "layers.hpp"

namespace triangle_utils
{

// Whether the library was built with METIS.
bool has_metis();

// The submodel of each cell, numbered from 0, that splits the layers into
// count submodels of about the same number of active cells, cutting few
// connections, by METIS. Throws Error if the library was built without
// METIS, count is not from 1 to the cell count, METIS fails, or it leaves a
// submodel empty.
std::vector<int> balanced_submodels(const Connections & connections, const Layers & layers,
                                    int count);

} // namespace triangle_utils

#endif
