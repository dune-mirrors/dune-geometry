// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#include "config.h"

#define DUNE_NO_EXTERN_QUADRATURERULES
#include "../quadraturerules.hh"
#undef DUNE_NO_EXTERN_QUADRATURERULES

// The tetrahedron rules are large, so they are instantiated in a separate
// translation unit that can be compiled in parallel with the others.

namespace Dune {

  // explicit template instantiations
  template class SimplexQuadratureRule<double, 3>;
  template class SimplexQuadratureRule<float, 3>;

} // namespace
