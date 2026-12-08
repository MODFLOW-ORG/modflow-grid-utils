// A balanced split of layers into submodels, by METIS.

#include "partition.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

#include "error.hpp"

#ifdef TRIANGLE_UTILS_METIS
#include <metis.h>
#endif

namespace triangle_utils
{

bool has_metis()
{
#ifdef TRIANGLE_UTILS_METIS
    return true;
#else
    return false;
#endif
}

std::vector<int> balanced_submodels(const Connections & connections, const Layers & layers,
                                    int count)
{
    const std::size_t cell_count = static_cast<std::size_t>(layers.cell_count);
    if (count < 1 || static_cast<std::size_t>(count) > cell_count)
        throw Error(message("the submodel count is ", count, ", but it must be from 1 to the ",
                            cell_count, " cells"));
    if (connections.offsets.size() != cell_count + 1)
        throw Error(message("the connections have ", connections.offsets.size() - 1,
                            " cells, but the layers have ", cell_count));
    if (!has_metis())
        throw Error("the library was built without METIS (meson setup -Dmetis=enabled)");
    std::vector<int> models(cell_count, 0);
    if (count == 1) return models;
#ifdef TRIANGLE_UTILS_METIS
    // each cell weighted by its active cells, at least 1
    std::vector<idx_t> weights(cell_count, 0);
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        for (int layer = 0; layer < layers.layer_count; layer++)
            if (layers.idomain[layer * cell_count + cell] > 0) weights[cell]++;
        weights[cell] = std::max<idx_t>(weights[cell], 1);
    }
    std::vector<idx_t> offsets(connections.offsets.begin(), connections.offsets.end());
    std::vector<idx_t> neighbors(connections.cells.begin(), connections.cells.end());
    idx_t vertices = static_cast<idx_t>(cell_count), constraints = 1, parts = count, cut = 0;
    std::vector<idx_t> part(cell_count);
    idx_t options[METIS_NOPTIONS];
    METIS_SetDefaultOptions(options);
    // the same split on every run
    options[METIS_OPTION_SEED] = 0;
    // each submodel in one piece where the grid allows
    options[METIS_OPTION_CONTIG] = 1;
    int status = METIS_PartGraphKway(&vertices, &constraints, offsets.data(), neighbors.data(),
                                     weights.data(), nullptr, nullptr, &parts, nullptr, nullptr,
                                     options, &cut, part.data());
    if (status != METIS_OK)
    {
        // a grid in pieces cannot be split into connected submodels
        options[METIS_OPTION_CONTIG] = 0;
        status = METIS_PartGraphKway(&vertices, &constraints, offsets.data(), neighbors.data(),
                                     weights.data(), nullptr, nullptr, &parts, nullptr, nullptr,
                                     options, &cut, part.data());
    }
    if (status != METIS_OK) throw Error(message("METIS failed with status ", status));
    std::copy(part.begin(), part.end(), models.begin());
    // METIS can leave a part empty when there are nearly as many as cells
    std::vector<bool> used(static_cast<std::size_t>(count), false);
    for (const int model : models) used[model] = true;
    for (int model = 0; model < count; model++)
        if (!used[model])
            throw Error(message("METIS left submodel ", model, " of ", count,
                                " empty; split into fewer submodels"));
#endif
    return models;
}

} // namespace triangle_utils
