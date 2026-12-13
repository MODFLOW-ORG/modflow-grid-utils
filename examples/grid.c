/* Build a grid of rows and columns with the modflow-grid-utils C API, print
   each cell's center, and free it. */

#include <stdio.h>
#include <stdlib.h>

#include "mgu.h"

int main(void)
{
    /* DIS column and row widths, in meters; rows are numbered from the top */
    const double delr[] = {100.0, 50.0, 100.0};
    const double delc[] = {80.0, 80.0};
    MguGrid * grid = NULL;
    int vertex_count = 0, cell_count = 0, corner_count = 0;
    double * centers = NULL;

    if (mgu_grid_structured(3, delr, 2, delc, 0.0, 0.0, 1, &grid) != MGU_OK ||
        mgu_grid_counts(grid, &vertex_count, &cell_count, &corner_count) != MGU_OK)
    {
        fprintf(stderr, "error: %s\n", mgu_last_error());
        mgu_grid_free(grid);
        return 1;
    }
    /* ask for the count, then pass an array of that size */
    centers = malloc(2 * (size_t)cell_count * sizeof(double));
    if (centers == NULL || mgu_grid_centers(grid, cell_count, centers) != MGU_OK)
    {
        fprintf(stderr, "error: %s\n", centers == NULL ? "out of memory" : mgu_last_error());
        free(centers);
        mgu_grid_free(grid);
        return 1;
    }
    printf("modflow-grid-utils %s: %d cells\n", mgu_version(), cell_count);
    /* the first cell is the top row's first column */
    if (cell_count != 6 || centers[0] != 50.0 || centers[1] != 120.0)
    {
        fprintf(stderr, "unexpected: %d cells, the first at %g %g\n", cell_count, centers[0],
                centers[1]);
        free(centers);
        mgu_grid_free(grid);
        return 1;
    }
    for (int cell = 0; cell < cell_count; cell++)
        printf("cell %d: %g %g\n", cell + 1, centers[2 * cell], centers[2 * cell + 1]);
    free(centers);
    mgu_grid_free(grid);

    /* a width that is not positive is an error, with the reason */
    const double bad[] = {100.0, -50.0};
    if (mgu_grid_structured(2, bad, 2, delc, 0.0, 0.0, 1, &grid) == MGU_OK)
    {
        mgu_grid_free(grid);
        return 1;
    }
    printf("expected error: %s\n", mgu_last_error());
    return 0;
}
