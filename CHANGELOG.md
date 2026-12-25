# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- the active lock on the queue of the `Modification` is taken by the
  `FlagLock` of SMS++, which does the same, rather than by a spin and a
  private guard (`ModUnlock`)

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

### Fixed

- `process_outstanding_Modification()` of `SatelliteSolver` and
  `DiscreteSatelliteSolver` takes the active lock on the queue of the
  `Modification` by a scoped lock, which is given back however the scope is
  left, also by an exception

- `SatelliteSolver` solved the subproblem of a `SatelliteBlock` with the
  threshold fixed to its largest value, hence its value was not a lower
  bound and a Lagrangian dual computed with it was not a bound on the
  optimum of the `ConstellationBlock`: the threshold is now optimized as
  well, by scanning the distances of the targets from each orbit, and the
  value is the optimum of the subproblem

## [0.3.0] - 2026-11-16


### Fixed

- the installed module `smspp.satellitesblock` could not be imported, since
  its package gave the interface of the module the target of the library by
  its name in the build tree, which an installed package does not have

## [0.2.0] - 2026-11-03

### Added

- the makefiles build the C++20 module `smspp.satellitesblock` when
  `SMSppMOD` is not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or
  later [see `lib/makefile-mod` of SMS++]

- the C++20 module `smspp.satellitesblock` (`src/SatellitesBlock.cppm`),
  which exports every name that the headers declare at namespace scope and
  re-exports `smspp`, so that a source file can write `import
  smspp.satellitesblock;` in place of the `#include` of the headers; it is
  built with the CMake option `SMSpp_BUILD_MODULE`, as the target
  `SMS++::SatellitesBlock_module`

### Changed

- the README points to the installation guide of the wiki
  (Installing-SMS++) for the channels that distribute SMS++

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

### Fixed

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- the makefiles of the tests and of the tools build also with g++: they
  take the option that stops at the first error and the one of the
  debugging information, which clang++ and g++ spell differently
  (`-ferror-limit=1` and `-glldb` against `-fmax-errors=1` and `-ggdb`),
  from `SMSppSWERR` and `SMSppSWDBG` of `lib/makefile-OS` of SMS++

## [0.1.0] - 2026-10-09

### Added

- ConstellationBlock, SatelliteBlock, SingleTargetBlock, MultiTargetBlock
  (and its MultiTargetBlockv2 variant) for the continuous Satellite
  Constellation Design Problem, with the SatelliteSolver that solves a
  SatelliteBlock by inspection

- DiscreteConstellationBlock and DiscreteSatelliteBlock for the version of
  the problem where the observability threshold of each satellite takes one
  of finitely many levels, with the DiscreteSatelliteSolver

- the two instances of the module in data/txt

- the unit test of the module on the core alone: the Block are in the
  factory, generating their abstract representation issues no Modification,
  and a second load() gives the same representation

- module structure generated from ModuleTemplate: version derived from the
  git tag, versioned shared library, relative install RPATH, the symbol that
  keeps the module linked, CI building the commit of its pipeline

### Fixed

- no Modification is issued while constructing the abstract representation
  (eNoMod/eNoBlck in the generate_* methods): this made the Blocks unusable
  as sub-Block of a Lagrangian decomposition

- a second load() rebuilds the Block from scratch: the sub-Block are
  deleted rather than leaked, and the flags saying which part of the
  abstract representation is there are reset, so that it is generated again

- load() reports a malformed instance with an exception (no altitude in
  [400, 1400] km, fewer than three where three are needed, latitude out of
  [-90, 90], fewer than two discretization points) instead of reading out
  of range or printing an error and going on, and the library prints
  nothing on the standard output

- the void observation constraints of DiscreteConstellationBlock name each
  Variable once, as a LinearFunction requires

- SatelliteSolver and DiscreteSatelliteSolver release their mutex on every
  return of compute(), read the coefficients of the Objective by Variable
  rather than by position, count its constant term, and have a solution
  only after a successful compute()

- is_feasible() of SatelliteBlock, SingleTargetBlock, MultiTargetBlockv2 and
  DiscreteSatelliteBlock checks the Variable and the constraints instead of
  always answering false, and the Solution of the Blocks read and write the
  Variable instead of being empty

- MultiTargetBlockv2 deleted twice the LinearFunction of two observation
  constraints that were never added to the model

[Unreleased]: https://gitlab.com/smspp/satellitesblock/-/compare/0.3.0...develop
[0.3.0]: https://gitlab.com/smspp/satellitesblock/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/satellitesblock/-/compare/0.1.0...0.2.0
[0.1.0]: https://gitlab.com/smspp/satellitesblock/-/tags/0.1.0
