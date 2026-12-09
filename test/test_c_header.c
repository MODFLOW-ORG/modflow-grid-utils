/* Tests that the C API header compiles as C, the library links from C, and
   its errors return a status, which the sanitizer build also checks. */

#include <stdio.h>
#include <string.h>

#include "mgu.h"

int main(void)
{
    const double vertex_xy[] = {0.0, 0.0, 1.0, 0.0, 0.0, 1.0};
    const int triangle_corners[] = {0, 1, 2};
    const int clockwise_corners[] = {0, 2, 1};
    MguMesh * mesh = NULL;
    int vertex_count = 0;
    int triangle_count = 0;

    int major = -1;
    int minor = -1;
    int patch = -1;

    mgu_version_numbers(&major, &minor, &patch);
    if (strcmp(mgu_version(), MGU_VERSION) != 0 || major != MGU_VERSION_MAJOR ||
        minor != MGU_VERSION_MINOR || patch != MGU_VERSION_PATCH)
    {
        printf("the library version is not the header version\n");
        return 1;
    }
    if (mgu_mesh_create(3, vertex_xy, 1, triangle_corners, &mesh) != MGU_OK ||
        mgu_mesh_counts(mesh, &vertex_count, &triangle_count) != MGU_OK || vertex_count != 3 ||
        triangle_count != 1)
    {
        printf("creating a mesh failed: %s\n", mgu_last_error());
        mgu_mesh_free(mesh);
        return 1;
    }
    mgu_mesh_free(mesh);

    /* a clockwise triangle and a null pointer return a status and no mesh */
    mesh = NULL;
    if (mgu_mesh_create(3, vertex_xy, 1, clockwise_corners, &mesh) != MGU_ERROR || mesh != NULL ||
        mgu_mesh_create(3, NULL, 0, NULL, &mesh) != MGU_INVALID_ARGUMENT || mesh != NULL)
    {
        printf("an error did not return its status\n");
        return 1;
    }
    mgu_mesh_free(NULL);
    return 0;
}
