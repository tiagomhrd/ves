#pragma once
#ifndef VES_ELEMENT_OPTIONS
#define VES_ELEMENT_OPTIONS

namespace ves {
    // Polynomial basis used by an element.
    enum class PolynomialBasis {
        // Monomials of (x - centroid) / diameter.
        ScaledMonomials,
        // Monomials of A * (x - centroid), in which A maps the element to one with the same inertia in every direction and unit diameter.
        // It is better conditioned for elongated or flat elements (see https://doi.org/10.1016/j.matcom.2023.10.003).
        InertialMonomials
    };

    // Polynomials that define the internal degrees of freedom, which are moments divided by the area (or volume).
    enum class InternalMoments {
        // Monomials of the chosen basis.
        Monomials,
        // Monomials of the chosen basis orthonormalized in the element (the average of the square of each one is 1), which improves the conditioning of high-order stiffness matrices.
        Orthonormal
    };

    // Both options change the meaning of the internal degrees of freedom, the default ones do not.
    struct ElementOptions {
        PolynomialBasis basis = PolynomialBasis::ScaledMonomials;
        InternalMoments moments = InternalMoments::Monomials;
    };
}

#endif
