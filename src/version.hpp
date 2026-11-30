// src/version.hpp
//
// Deliberately trivial: this is the one compiled translation unit that
// exists purely to prove the CMake static-library + CTest skeleton works
// (compiler, Eigen include path, doctest include path, linker, archiver)
// *before* any physics is added. src/kinematics.hpp and src/constitutive.hpp
// are header-only (inline functions operating on Eigen types) and need no
// .cpp of their own.

#pragma once

#include <string>

namespace lca::fea {

/// Project version tag for this phase. Bumped by hand at phase boundaries;
/// not derived from git describe or similar, to keep the build fully
/// offline and reproducible.
std::string version();

}  // namespace lca::fea
