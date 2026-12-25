# SatellitesBlock

[![Pipeline](https://gitlab.com/smspp/satellitesblock/badges/develop/pipeline.svg)](https://gitlab.com/smspp/satellitesblock/-/pipelines?ref=develop)
[![Release](https://gitlab.com/smspp/satellitesblock/-/badges/release.svg)](https://gitlab.com/smspp/satellitesblock/-/releases)
[![Doxygen](https://img.shields.io/badge/docs-Doxygen-blue)](https://smspp.gitlab.io/smspp-project/)
[![Sphinx](https://img.shields.io/badge/docs-Sphinx-blue)](https://smspp.gitlab.io/smspp-project/sphinx/api/SatellitesBlock/index.html)
[![Manual](https://img.shields.io/badge/docs-Manual-blue)](https://smspp.gitlab.io/smspp-project/manual/)
[![C++ Standard](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPL_v3-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0)
[![Platforms](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)](https://github.com/SMSpp-Project/smspp-project/actions/workflows/platforms.yml)

Implementation of different `Block` for the Satellite Constellation Design
Problem (SCDP) for the minimization of the number of satellites in the
constellation or of the sum of the maximum revisit times per target. In the
continuous case these are `SatelliteBlock`, `SingleTargetBlock`,
`MultiTargetBlock` (with its `MultiTargetBlockv2` variant) and the
`ConstellationBlock` that aggregates them, together with the `SatelliteSolver`
that solves a `SatelliteBlock` by inspection; in the discrete case, where the
observability threshold of each satellite takes one of finitely many levels,
they are `DiscreteSatelliteBlock` and `DiscreteConstellationBlock`, together
with the `DiscreteSatelliteSolver`. The two Solver are meant for the
sub-problems of a Lagrangian decomposition of the corresponding
constellation, e.g., by the `LagrangianDualSolver`.

Two small instances, one for the constellation Blocks and one for
`MultiTargetBlock`, are in [data/txt](data/txt).

The formulations implemented here are described in the working papers
"A MILP approach to minimize the average of maximum revisit times in small
satellite constellation design problems" and "On the Lagrangian relaxation
for the satellite constellation design problem" by L. Mencarelli (2025).


## Getting started

These instructions will let you build the `SatellitesBlock` module on
your system.

The channels that distribute SMS++ are listed in its [installation
guide](https://smspp.gitlab.io/smspp-project/latest/manual/chapters/E-installing.html); what
follows is about building the module yourself.

### Requirements

- The [SMS++ core library](https://gitlab.com/smspp/smspp) and its
  requirements.

### Build and install with CMake

Configure and build the library with:

```sh
mkdir build
cd build
cmake ..
cmake --build .
```

The library has the same configuration options of
[SMS++](https://smspp.gitlab.io/smspp-project/latest/manual/guides/Customize-the-Configuration.html).

Optionally, install the library in the system with:

```sh
cmake --install .
```

### Usage with CMake

After the library is built, you can use it in your CMake project with:

```cmake
find_package(SatellitesBlock)
target_link_libraries(<my_target> SMS++::SatellitesBlock)
```

### Build and install with makefiles

Carefully hand-crafted makefiles have also been developed for those unwilling
to use CMake. Makefiles build the executable in-source (in the same directory
tree where the code is) as opposed to out-of-source (in the copy of the
directory tree constructed in the build/ folder) and therefore it is more
convenient when having to recompile often, such as when developing/debugging
a new module, as opposed to the compile-and-forget usage envisioned by CMake.

Each executable using `SatellitesBlock` has to include a "main makefile" of
the module, which typically is either [makefile-c](makefile-c) including all
necessary libraries comprised the "core SMS++" one, or
[makefile-s](makefile-s) including all necessary libraries but not the "core
SMS++" one (for the common case in which this is used together with other
modules that already include them). These in turn recursively include all the
required other makefiles, hence one should only need to edit the "main
makefile" for compilation type (C++ compiler and its options) and it all
should be good to go. In case some of the external libraries are not at their
default location, it should only be necessary to create the
`../extlib/makefile-paths` out of the `extlib/makefile-default-paths-*` for
your OS `*` and edit the relevant bits (commenting out all the rest).

Check the [SMS++ configuration guide](https://smspp.gitlab.io/smspp-project/latest/manual/guides/Customize-the-Configuration.html#location-of-external-libraries)
for further details.


## Getting help

If you need support, you want to submit bugs or propose a new feature, you
can [open a new issue](https://gitlab.com/smspp/satellitesblock/-/issues/new).


## Contributing

Please read [CONTRIBUTING.md](CONTRIBUTING.md) for details on our code of
conduct, and the process for submitting merge requests to us.


## Authors

### Current Lead Authors

- **Luca Mencarelli**  
  Dipartimento di Informatica  
  Università di Pisa

- **Donato Meoli**  
  Dipartimento di Informatica  
  Università di Pisa

### Contributors


## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html) -
see the [LICENSE](LICENSE) file for details.


## Disclaimer

The code is currently provided free of charge under an open-source license.
As such, it is provided "*as is*", without any explicit or implicit warranty
that it will properly behave or it will suit your needs. The Authors of
the code cannot be considered liable, either directly or indirectly, for
any damage or loss that anybody could suffer for having used it. More
details about the non-warranty attached to this code are available in the
license description file.
