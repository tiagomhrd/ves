#include "ves_internal.h"
#include "mnl/include/glq.hpp"
#include "mnl/include/mnl.hpp"
#include "ptp/ptp/src/ptp.h"
#include <Eigen/Eigen/Cholesky>
#include <Eigen/Eigen/Eigenvalues>
#include <algorithm>
#include <stdexcept>
namespace ves {
    double _pow(double base, int exp)
    {
        double result = 1.;
        for (;;)
        {
            if (exp & 1)
                result *= base;
            exp >>= 1;
            if (!exp)
                break;
            base *= base;
        }

        return result;
    }
    const std::vector<double> EdgeNodePositions(const int order)
    {
        std::vector<double> out(size_t(order - 1));
        const auto gl = mnl::GaussLobattoR(2 * (order + 1) - 3);
        std::transform(gl.cbegin() + 2, gl.cend(), out.begin(), [](const auto& pair){ return pair[0]; });
        std::sort(out.begin(), out.end());
        return out;
    }
    const std::vector<double> LobattoNodePositions(const int order)
    {
        std::vector<double> out(size_t(order + 1));
        const auto gl = mnl::GaussLobattoR(2 * (order + 1) - 3);
        std::transform(gl.cbegin(), gl.cend(), out.begin(), [](const auto& pair){ return pair[0]; });
        std::sort(out.begin(), out.end());
        return out;
    }
    const std::vector<std::array<double, 2>> LobattoQuadratureOrdered(const int order)
    {
        auto gl = mnl::GaussLobattoR(2 * (order + 1) - 3);
        std::sort(gl.begin(), gl.end(), [](const auto& p1, const auto& p2){ return p1[0] < p2[0];});
        return gl;
    }
    const double LagrangePolynomialEvaluation(const std::vector<double> &NodePositions, const size_t functionIndex, const double xsi)
    {
        const double xj = NodePositions[functionIndex];
        double value = 1.0;
        for (const auto& xm : NodePositions) {
            if (xm == xj)
                continue;
            value *= (xsi - xm) / (xj - xm);
        }
        return value;
    }
    const Eigen::Vector2d WeightedNormalFromLine(const Eigen::Vector2d &start, const Eigen::Vector2d &end)
    {
        return Eigen::Vector2d(end(1) - start(1), start(0) - end(0));
    }
    const Eigen::Vector2d NormalFromLine(const Eigen::Vector2d &start, const Eigen::Vector2d &end)
    {
        return WeightedNormalFromLine(start, end).normalized();
    }
    // Inverse of the square root of the inertia matrix, computed from integrals of monomials up to second order around the centroid.
    template <typename PSpace, int dim>
    static const Eigen::Matrix<double, dim, dim> InverseSqrtInertia(const std::vector<double>& integrals)
    {
        Eigen::Matrix<double, dim, dim> inertia;
        for (int i = 0; i < dim; ++i)
            for (int j = 0; j < dim; ++j)
                inertia(i, j) = integrals[PSpace::Product(1 + i, 1 + j)] / integrals[0];
        return Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, dim, dim>>(inertia).operatorInverseSqrt();
    }
    const Eigen::Matrix2d ComputeBasisTransform(const std::vector<Eigen::Vector2d>& polygon, const Eigen::Vector2d& centroid, const PolynomialBasis basis)
    {
        const Eigen::Matrix2d scaling = Eigen::Matrix2d::Identity() / ptp::Polygon2D::Diameter(polygon);
        if (basis == PolynomialBasis::ScaledMonomials)
            return scaling;

        std::vector<Eigen::Vector2d> mapped(polygon.size());
        std::transform(polygon.cbegin(), polygon.cend(), mapped.begin(), [&](const auto& pt) { return Eigen::Vector2d(scaling * (pt - centroid)); });
        const Eigen::Matrix2d transform = InverseSqrtInertia<mnl::PSpace2D, 2>(ptp::Polygon2D::MonomialIntegrals(mapped, 2)) * scaling;
        std::transform(polygon.cbegin(), polygon.cend(), mapped.begin(), [&](const auto& pt) { return Eigen::Vector2d(transform * (pt - centroid)); });
        return transform / ptp::Polygon2D::Diameter(mapped);
    }
    const Eigen::Matrix3d ComputeBasisTransform(const std::vector<Eigen::Vector3d>& vertices, const std::vector<std::vector<size_t>>& faces, const Eigen::Vector3d& centroid, const PolynomialBasis basis)
    {
        const Eigen::Matrix3d scaling = Eigen::Matrix3d::Identity() / ptp::Polyhedron::Diameter(vertices);
        if (basis == PolynomialBasis::ScaledMonomials)
            return scaling;

        std::vector<Eigen::Vector3d> mapped(vertices.size());
        std::transform(vertices.cbegin(), vertices.cend(), mapped.begin(), [&](const auto& pt) { return Eigen::Vector3d(scaling * (pt - centroid)); });
        const Eigen::Matrix3d transform = InverseSqrtInertia<mnl::PSpace3D, 3>(ptp::Polyhedron::MonomialIntegrals(mapped, faces, 2)) * scaling;
        std::transform(vertices.cbegin(), vertices.cend(), mapped.begin(), [&](const auto& pt) { return Eigen::Vector3d(transform * (pt - centroid)); });
        return transform / ptp::Polyhedron::Diameter(mapped);
    }
    const Eigen::MatrixXd ComputeMomentFactor(const Eigen::MatrixXd& massMatrix, const InternalMoments moments)
    {
        const auto n = massMatrix.rows();
        if (moments == InternalMoments::Monomials || n == 0)
            return Eigen::MatrixXd::Identity(n, n);

        // The first monomial is 1, so its integral is the area (or volume)
        const Eigen::LLT<Eigen::MatrixXd> cholesky(massMatrix / massMatrix(0, 0));
        if (cholesky.info() != Eigen::Success)
            throw std::runtime_error("ves: the internal moments could not be orthonormalized, the monomials are too ill-conditioned for this element and order. Try PolynomialBasis::InertialMonomials.");
        return cholesky.matrixL();
    }
}
