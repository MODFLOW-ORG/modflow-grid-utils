# the version as macros, for a caller to check at compile time
# a pre-release (0.1.0a1) keeps its suffix only in MGU_VERSION
version_parts = meson.project_version().split('.')
foreach suffix : ['a', 'b', 'rc']
  version_parts = [
    version_parts[0],
    version_parts[1],
    version_parts[2].split(suffix)[0],
  ]
endforeach
numeric_version = '.'.join(version_parts)
abi_version = version_parts[0]
if abi_version == '0'
  abi_version = '0.' + version_parts[1]
endif
version_data = configuration_data()
version_data.set_quoted('MGU_VERSION', meson.project_version())
version_data.set('MGU_VERSION_MAJOR', version_parts[0])
version_data.set('MGU_VERSION_MINOR', version_parts[1])
version_data.set('MGU_VERSION_PATCH', version_parts[2])
version_header = configure_file(
  input: 'mgu_version.h.in',
  output: 'mgu_version.h',
  configuration: version_data,
)
if not python_package
  install_headers(version_header)
endif

version_dep = declare_dependency(
  include_directories: include_directories('.'),
  sources: version_header,
)

# shapelib (shapelib/README.md), vendored and built as distributed, with the
# floating-point options of the C++ and without its warnings
c = meson.get_compiler('c')
shapelib_lib = static_library(
  'shapelib',
  'shapelib/dbfopen.c',
  'shapelib/safileio.c',
  'shapelib/shpopen.c',
  c_args: c.get_supported_arguments(compile_args + ['-Wno-stringop-overflow']) +
  ['-D_CRT_SECURE_NO_WARNINGS'],
  override_options: ['warning_level=0'],
)

# METIS, for the balanced split into submodels, where the metis option
# enables it, from metis_dir, with conda's Library on Windows; its shared
# library is found through an rpath to it
fs = import('fs')
metis_dep = declare_dependency()
if get_option('metis').allowed()
  metis_prefix = get_option('metis_dir')
  metis_libs = []
  metis_includes = []
  if metis_prefix != ''
    foreach root : [metis_prefix, metis_prefix / 'Library']
      if fs.is_dir(root / 'lib')
        metis_libs += root / 'lib'
      endif
      if fs.is_dir(root / 'include')
        metis_includes += root / 'include'
      endif
    endforeach
  endif
  # -I, since pixi's environment is inside the source tree, where
  # include_directories() takes no absolute path
  metis_args = []
  foreach dir : metis_includes
    metis_args += '-I' + dir
  endforeach
  metis_lib = cpp.find_library(
    'metis',
    dirs: metis_libs,
    has_headers: ['metis.h'],
    header_args: metis_args,
    required: get_option('metis'),
  )
  if metis_lib.found()
    metis_rpath = []
    if host_machine.system() != 'windows'
      foreach dir : metis_libs
        metis_rpath += '-Wl,-rpath,' + dir
      endforeach
    endif
    metis_dep = declare_dependency(
      dependencies: metis_lib,
      compile_args: metis_args + ['-DMGU_METIS'],
      link_args: metis_rpath,
    )
  endif
endif

# the core, which works on meshes in memory, and reads shapefiles; the C API
# and the command line are built on it
core_lib = static_library(
  'mgu_core',
  'basins.cpp',
  'connections.cpp',
  'export_files.cpp',
  'features.cpp',
  'geometry.cpp',
  'ghost_nodes.cpp',
  'grid.cpp',
  'improve.cpp',
  'join.cpp',
  'layer_grids.cpp',
  'layers.cpp',
  'mesh.cpp',
  'modflow_files.cpp',
  'parallel.cpp',
  'partition.cpp',
  'quality.cpp',
  'refine.cpp',
  'run_triangle.cpp',
  'shapefile.cpp',
  'structured.cpp',
  'submodels.cpp',
  dependencies: [triangle_dep, dependency('threads'), metis_dep],
  link_with: shapelib_lib,
)
core_dep = declare_dependency(
  include_directories: include_directories('.'),
  link_with: core_lib,
  dependencies: [triangle_dep, version_dep, dependency('threads'), metis_dep],
)

# the C API as a shared library that exports only the API; Windows uses
# mgu.def
export_args = []
export_files = []
if host_machine.system() == 'darwin'
  export_args = ['-Wl,-exported_symbols_list,' + meson.current_source_dir() / 'mgu.exports']
  export_files = ['mgu.exports']
elif host_machine.system() != 'windows'
  export_args = ['-Wl,--version-script=' + meson.current_source_dir() / 'mgu.map']
  export_files = ['mgu.map']
endif
if python_package
  static_runtime_args = []
  if cpp.get_id() == 'gcc'
    static_runtime_args = ['-static-libstdc++', '-static-libgcc']
  endif
  # in the Python package beside the module, unversioned, since a wheel has
  # no symbolic links, with gcc's runtime libraries linked in, so the
  # package needs nothing beside it
  api_lib = shared_library(
    'mgu',
    'mgu.cpp',
    dependencies: core_dep,
    name_prefix: 'lib',
    vs_module_defs: 'mgu.def',
    link_args: export_args + static_runtime_args,
    link_depends: export_files,
    install: true,
    install_dir: import('python').find_installation().get_install_dir(pure: false) / 'mgu',
  )
else
  api_lib = shared_library(
    'mgu',
    'mgu.cpp',
    dependencies: core_dep,
    name_prefix: 'lib',
    version: numeric_version,
    # before 1.0 a minor release may break the ABI, so it names the library
    soversion: abi_version,
    darwin_versions: [abi_version, numeric_version],
    vs_module_defs: 'mgu.def',
    link_args: export_args,
    link_depends: export_files,
    install: true,
  )
  install_headers('mgu.h')
endif
api_dep = declare_dependency(
  include_directories: include_directories('.'),
  link_with: api_lib,
  dependencies: version_dep,
)

# Triangle's files and the command line, built on the C API
triangle_headers_dep = triangle_dep.partial_dependency(includes: true)
files_lib = static_library(
  'mgu_files',
  # also in the core, for the C API, which exports none of it
  'modflow_files.cpp',
  'triangle_files.cpp',
  dependencies: triangle_headers_dep,
)
files_dep = declare_dependency(
  include_directories: include_directories('.'),
  link_with: files_lib,
  dependencies: triangle_headers_dep,
)
program_rpath = host_machine.system() == 'darwin' ? '@loader_path/../lib' : '$ORIGIN/../lib'
program = executable(
  'mgu',
  'main.cpp',
  dependencies: [api_dep, files_dep],
  build_by_default: not python_package,
  install: not python_package,
  install_rpath: program_rpath,
)
