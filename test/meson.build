foreach name : ['basins', 'connections', 'export_files', 'features', 'geometry', 'ghost_nodes', 'grid', 'improve', 'join', 'layer_grids', 'layers', 'mesh', 'partition', 'quality', 'refine', 'shapefile', 'structured', 'submodels', 'triangulate', 'version']
  test(
    name,
    executable(
      'test_' + name,
      'test_' + name + '.cpp',
      dependencies: [core_dep, gtest_dep],
    ),
    # the threads test smooths 150,000 vertices, which the sanitizers slow
    # past the default 30 s
    timeout: name == 'improve' ? 300 : 30,
  )
endforeach

test(
  'triangle_files',
  executable(
    'test_triangle_files',
    'test_triangle_files.cpp',
    dependencies: [files_dep, gtest_dep],
  ),
)

# the C API header from C
test(
  'c_header',
  executable(
    'test_c_header',
    'test_c_header.c',
    dependencies: api_dep,
  ),
)

# the C API from several threads at once
test(
  'c_api_threads',
  executable(
    'test_c_api_threads',
    'test_c_api_threads.cpp',
    dependencies: [api_dep, gtest_dep],
  ),
)

# the examples of calling the library from C and, with a Fortran compiler,
# Fortran
test(
  'example_c',
  executable('example_grid_c', '../examples/grid.c', dependencies: api_dep),
)
if add_languages('fortran', required: false, native: false)
  test(
    'example_fortran',
    executable(
      'example_grid_fortran',
      '../examples/grid.f90',
      dependencies: api_dep,
      link_language: 'fortran',
    ),
  )
endif

# the C API through ctypes, and the program; not under the sanitizers, whose
# runtime must be loaded before Python starts
python = import('python').find_installation(modules: ['pytest'])
python_env = environment()
python_env.set('MGU_LIBRARY', api_lib.full_path())
python_env.set('MGU_PROGRAM', program.full_path())
python_env.set('PYTHONDONTWRITEBYTECODE', '1')
# where Windows finds the library's DLL for the program
python_env.prepend('PATH', meson.project_build_root() / 'src')
if get_option('b_sanitize') == 'none'
  test(
    'python',
    python,
    args: ['-m', 'pytest', '-p', 'no:cacheprovider', meson.current_source_dir() / 'python'],
    env: python_env,
    depends: [api_lib, program],
    # the tests took 21 to 28 s on the macOS runners, against the default of
    # 30 s, and one run of the layers pull request (#60) exceeded it
    timeout: 120,
  )
endif
