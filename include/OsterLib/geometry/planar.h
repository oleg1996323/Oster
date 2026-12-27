#pragma once
#include "OsterLib/geometry/definitions.h"
#include "OsterLib/geometry/properties.h"

namespace geometry{
    template<typename G>
    properties::Planarity<G::dimensions(),typename G::domain> planar(const G& geom);

    template<uint64_t DIMENSION>
    struct Planar
    {
        template<typename G>
        properties::Planarity<G::dimensions(),typename G::domain> operator()(
            const G& geom) 
            const noexcept
        {
            static_assert(G::dimensions()>0);
            return planar(geom);
        }
    };
}