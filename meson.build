project(
  'modflow-grid-utils',
  # C and C++ are added below, unless only the Python module is installed
  [],
  version: '0.1.0',
  license: 'CC0-1.0',
  meson_version: '>= 1.3.1',
  default_options: [
    'cpp_std=c++20',
    'buildtype=release',
    'warning_level=3',
  ],
)

python_package = get_option('python')
# the C API library, which a Python package may leave out to load the one a
# conda package installs
library = not python_package or get_option('python_library')

if library
  add_languages('c', 'cpp', native: false)
  cpp = meson.get_compiler('cpp')
  cpp_id = cpp.get_id()

  # keep floating-point results the same across compilers, as gridgen does: no
  # value-unsafe optimizations and no fused multiply-adds
  compile_args = []
  if cpp_id == 'intel-llvm'
    compile_args += ['-fp-model=precise']
  elif cpp_id in ['intel-llvm-cl', 'msvc']
    # MSVC does not contract with /fp:precise unless /fp:contract is given
    compile_args += ['/fp:precise']
  endif
  if cpp_id in ['gcc', 'clang', 'intel-llvm']
    compile_args += ['-ffp-contract=off']
  elif cpp_id in ['clang-cl', 'intel-llvm-cl']
    compile_args += ['/clang:-ffp-contract=off']
  endif

  # global so GoogleTest is built with the same options; Triangle sets its own
  add_global_arguments(cpp.get_supported_arguments(compile_args), language: 'cpp')

  # Triangle from MODFLOW-ORG/triangle (subprojects/triangle.wrap), linked
  # statically, without the warnings of its source, which is kept as
  # distributed
  triangle_dep = dependency(
    'triangle',
    default_options: ['default_library=static', 'warning_level=0'],
  )

  subdir('src')
endif

if python_package
  # the module, beside the library src/meson.build installs, with the
  # licenses of modflow-grid-utils, Triangle, and shapelib and the notice of
  # their source
  python = import('python').find_installation()
  python.install_sources(
    'python/mgu/__init__.py',
    'python/mgu/_features.py',
    'python/mgu/_library.py',
    # pure when the library is left out, so the package is the same for every
    # platform
    pure: not library,
    subdir: 'mgu',
  )
  install_data(
    'LICENSE',
    'LICENSE-Triangle',
    'LICENSE-shapelib',
    'NOTICE',
    install_dir: python.get_install_dir(pure: not library) / 'mgu',
    install_tag: 'runtime',
  )
elif get_option('tests')
  # GoogleTest is built as a static library, as in gridgen
  gtest_dep = dependency(
    'gtest_main',
    version: '>=1.17',
    default_options: ['default_library=static'],
  )

  subdir('test')
endif
