#include "V2D.h"

#include <Eigen/Eigen/Dense>
#include <ptp/ptp/src/ptp.h>
#include <mnl/include/mnl.hpp>

#include "ves_internal.h"

namespace ves {
    V2D::V2D(const std::vector<Eigen::Vector2d> &polygon, const int order, const int maxMonomialOrder, const ElementOptions& options)
        : m_Polygon{polygon}, m_Order{order}, m_InvDiameter{pow(ptp::Polygon2D::Diameter(polygon), -1.)}, m_Options{options}
    {
        // Centroid
        std::vector<double> integrals = ptp::Polygon2D::MonomialIntegrals(m_Polygon, 1);
        m_Centroid = Eigen::Vector2d(integrals[1], integrals[2]) / integrals[0];
        m_BasisTransform = ComputeBasisTransform(m_Polygon, m_Centroid, m_Options.basis);
        
        // Scaled Monomial Integrals
        m_SMIntegrals = ScaledMonomialIntegrals(std::max(maxMonomialOrder, 2 * order));

        // Method Matrices
        Init();
    }
    void V2D::Init()
    {
        const Eigen::MatrixXd GGrad = GGrad_Impl();
        const Eigen::MatrixXd BGrad = BGrad_Impl();
        m_PiGrad = GGrad.lu().solve(BGrad); // ldlt seems to be imprecise here.
        

        const Eigen::MatrixXd G0 = G0_Impl();
        const Eigen::MatrixXd B0 = B0_Impl();
        m_Pi0 = G0.ldlt().solve(B0);
    }
    const double V2D::Area() const
    {
        return m_SMIntegrals[0];
    }
    const Eigen::Vector2d V2D::Centroid() const
    {
        return m_Centroid;
    }
    const double V2D::InverseDiameter() const
    {
        return m_InvDiameter;
    }
    const Eigen::MatrixXd V2D::D() const
    {
        return D_Impl();
    }
    const Eigen::MatrixXd V2D::GGradTilde() const
    {
        return GGradTilde_Impl();
    }
    const Eigen::MatrixXd V2D::PiGrad() const
    {
        return m_PiGrad;
    }
    const Eigen::MatrixXd V2D::Pi0() const
    {
        return m_Pi0;
    }
    const Eigen::MatrixXd V2D::GGrad() const
    {
        return GGrad_Impl();
    }
    const Eigen::MatrixXd V2D::G0() const
    {
        return G0_Impl();
    }
    const Eigen::MatrixXd V2D::BGrad() const
    {
        return BGrad_Impl();
    }
    const double V2D::SM(const int alpha, const Eigen::Vector2d &pos) const
    {
        if (alpha == -1)
            return 0.0;
        if (alpha == 0)
            return 1.0;
        const Eigen::Vector2d scaledPos = ScaledCoord(pos);
        return _pow(scaledPos(0), mnl::PSpace2D::Exponent(alpha, 0)) * _pow(scaledPos(1), mnl::PSpace2D::Exponent(alpha, 1));
    }
    const double V2D::SMIntegral(const int alpha) const
    {
        if (alpha < 0)
            return 0.0;
        return m_SMIntegrals[(size_t) alpha];
    }
    const double *V2D::IntegralData() const
    {
        return m_SMIntegrals.data();
    }
    const Eigen::Matrix2d V2D::BasisTransform() const
    {
        return m_BasisTransform;
    }
    const Eigen::MatrixXd V2D::MomentFactor() const
    {
        const int nInner = mnl::PSpace2D::SpaceDim(m_Order - 2);
        Eigen::MatrixXd mass(nInner, nInner);
        for (int alpha = 0; alpha < nInner; ++alpha)
            for (int beta = 0; beta < nInner; ++beta)
                mass(alpha, beta) = SMIntegral(mnl::PSpace2D::Product(alpha, beta));
        return ComputeMomentFactor(mass, m_Options.moments);
    }
    const Eigen::Vector2d V2D::ScaledCoord(const Eigen::Vector2d &pos) const
    {
        return m_BasisTransform * (pos - m_Centroid);
    }
    const std::vector<double> V2D::ScaledMonomialIntegrals(const int maxOrder) const
    {
        // Get scaled version of polygon
        std::vector<Eigen::Vector2d> scaledPoints(m_Polygon.size());
        std::transform(m_Polygon.cbegin(), m_Polygon.cend(), scaledPoints.begin(), [this](const auto& pt) { return ScaledCoord(pt); });
        
        // Compute integrals
        std::vector<double> Integrals = ptp::Polygon2D::MonomialIntegrals(scaledPoints, maxOrder);
        
        // Adjust jacobian
        const double jacobian = 1. / m_BasisTransform.determinant();
        std::transform(Integrals.begin(), Integrals.end(), Integrals.begin(), [&jacobian](double integral){ return integral * jacobian; });
        
        return Integrals;
    }
    const Eigen::MatrixXd V2D::D_Impl() const
    {
        const int nV = (int) m_Polygon.size();
        const int nInner = mnl::PSpace2D::SpaceDim(m_Order - 2);
        const int nDOF = m_Order * nV + nInner;
        const int nk = mnl::PSpace2D::SpaceDim(m_Order);
        Eigen::MatrixXd D = Eigen::MatrixXd::Zero(nDOF, nk);
        // Boundary terms
        // Vertices
        D.block(0, 0, m_Order * nV, 1).setOnes();
        int v = 0;
        for (const auto& point : m_Polygon){
            for (int alpha = 1; alpha < nk; ++alpha)
                D(v, alpha) = SM(alpha, point);
            ++v;
        }
        if (m_Order == 1)
            return D;

        // Edge Nodes
        const auto edgePositions = EdgeNodePositions(m_Order);
        const int nEdgePoints = (int) edgePositions.size();
        for (int v = 0; v < nV; ++v){
            for (int e = 0; e < nEdgePoints; ++e){
                const double xi = edgePositions[e]; 
                const Eigen::Vector2d point = (1. - xi) * m_Polygon[v] + xi * m_Polygon[(v + 1) % nV];
                for (int alpha = 1; alpha < nk; ++alpha)
                    D(nV + v * nEdgePoints + e, alpha) = SM(alpha, point);
            }
        }

        // Internal DOFs
        for (int alpha = 0; alpha < nInner; ++alpha)
            for (int beta = 0; beta < nk; ++beta)
                D(m_Order * nV + alpha, beta) = SMIntegral(mnl::PSpace2D::Product(alpha, beta));
        D.block(m_Order * nV, 0, nInner, nk) /= Area();
        if (m_Options.moments == InternalMoments::Orthonormal)
            D.bottomRows(nInner) = MomentFactor().triangularView<Eigen::Lower>().solve(D.bottomRows(nInner)).eval();
        return D;
    }
    const Eigen::MatrixXd V2D::GGradTilde_Impl() const
    {
        const int nk = mnl::PSpace2D::SpaceDim(m_Order);
        Eigen::MatrixXd G = Eigen::MatrixXd::Zero(nk, nk);
        // Products of the gradients, in terms of the ones in scaled coordinates
        const Eigen::Matrix2d metric = m_BasisTransform * m_BasisTransform.transpose();
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                if (metric(i, j) == 0.0) // No cross terms for scaled monomials
                    continue;
                for (int alpha = 1; alpha < nk; ++alpha) {
                    const int alphaE = mnl::PSpace2D::Exponent(alpha, i);
                    if (alphaE == 0)
                        continue;
                    const int alphaD = mnl::PSpace2D::D(alpha, i);
                    for (int beta = 1; beta < nk; ++beta) {
                        const int betaE = mnl::PSpace2D::Exponent(beta, j);
                        if (betaE == 0)
                            continue;
                        G(alpha, beta) += metric(i, j) * alphaE * betaE * SMIntegral(mnl::PSpace2D::Product(alphaD, mnl::PSpace2D::D(beta, j)));
                    }
                }
            }
        }
        return G;
    }
    const Eigen::MatrixXd V2D::GGrad_Impl() const
    {
        const int nk = mnl::PSpace2D::SpaceDim(m_Order);
        Eigen::MatrixXd G = GGradTilde_Impl();

        // Add P0
        if (m_Order == 1){
            // First order P0(m_alpha) is the average value of m_alpha on the vertices
            // This can be obtained directly from the D matrix, which contains every monomial evaluated at every node.
            const int nV = (int) m_Polygon.size();
            G.row(0) = D_Impl().transpose() * Eigen::VectorXd::Ones(nV) / nV;
            return G;
        }

        // P0(m_alpha) for higher order is the average value over the domain.
        // Integrals for alpha = 1 and 2 is 0, because scaled monomials have origin on the centroid
        for (int alpha = 3; alpha < nk; ++alpha)
            G(0, alpha) = SMIntegral(alpha);
        G.row(0) /= Area();
        // Integral for alpha = 0 is left out to avoid unnecessary additional division
        G(0,0) = 1.;
        return G;
    }
    const Eigen::MatrixXd V2D::BGrad_Impl() const
    {
        const int nV = (int) m_Polygon.size();
        const int nInner = mnl::PSpace2D::SpaceDim(m_Order - 2);
        const int nDOF = m_Order * nV + nInner;
        const int nk = mnl::PSpace2D::SpaceDim(m_Order);
        Eigen::MatrixXd B = Eigen::MatrixXd::Zero(nk, nDOF);

        // Boundary term for vertices
        const auto& lobattoQuad = LobattoQuadratureOrdered(m_Order);
        const double vertexWeight = lobattoQuad[0][1];
        for (int v = 1; v <= nV; ++v) {
            const int previous = v - 1,
                      current = v % nV,
                      next = (v + 1) % nV;
            const Eigen::Vector2d weightedNormalCombination = 
                WeightedNormalFromLine(m_Polygon[previous], m_Polygon[current]) + 
                WeightedNormalFromLine(m_Polygon[current], m_Polygon[next]);
            // The gradients below are in scaled coordinates
            const Eigen::Vector2d scaledNormalCombination = m_BasisTransform * weightedNormalCombination;

            for (int alpha = 1; alpha < nk; ++alpha){
                const Eigen::Vector2d gradAlpha(
                    mnl::PSpace2D::Exponent(alpha, 0) * SM(mnl::PSpace2D::D(alpha, 0), m_Polygon[current]),
                    mnl::PSpace2D::Exponent(alpha, 1) * SM(mnl::PSpace2D::D(alpha, 1), m_Polygon[current]));
                B(alpha, current) += gradAlpha.dot(scaledNormalCombination) * vertexWeight;
            }
        }

        if (m_Order == 1) {
            // If first order, add P0 and return
            B.row(0) = Eigen::VectorXd::Ones(nV) / nV;
            return B;
        }

        // Boundary term for edges
        const int nEdgeNodes = (int)(lobattoQuad.size() - 2);
        for (int v = 1; v < nV + 1; ++v) {
            const int start = v - 1,
                      end = v % nV;
            const Eigen::Vector2d scaledNormal = m_BasisTransform * WeightedNormalFromLine(m_Polygon[start], m_Polygon[end]);
            for (int e = 0; e < nEdgeNodes; ++e){
                const Eigen::Vector2d pos = (1 - lobattoQuad[1 + e][0]) * m_Polygon[start] + lobattoQuad[1 + e][0] * m_Polygon[end];
                for (int alpha = 1; alpha < nk; ++alpha){
                    const Eigen::Vector2d gradAlpha(
                        mnl::PSpace2D::Exponent(alpha, 0) * SM(mnl::PSpace2D::D(alpha, 0), pos),
                        mnl::PSpace2D::Exponent(alpha, 1) * SM(mnl::PSpace2D::D(alpha, 1), pos));
                    B(alpha, nV + nEdgeNodes * start + e) += gradAlpha.dot(scaledNormal) * lobattoQuad[1 + e][1];
                }
            }
        }

        // Laplacian term
        const double area = SMIntegral(0);
        const Eigen::Matrix2d metric = m_BasisTransform * m_BasisTransform.transpose();
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                if (metric(i, j) == 0.0) // No mixed derivatives for scaled monomials
                    continue;
                for (int beta = 0; beta < nInner; ++beta) {
                    const int dAlpha = mnl::PSpace2D::AD(beta, i),
                              alpha = mnl::PSpace2D::AD(dAlpha, j);
                    B(alpha, m_Order * nV + beta) -= area * metric(i, j) * mnl::PSpace2D::Exponent(alpha, j) * mnl::PSpace2D::Exponent(dAlpha, i);
                }
            }
        }
        if (m_Options.moments == InternalMoments::Orthonormal)
            B.rightCols(nInner) = (B.rightCols(nInner) * MomentFactor()).eval();

        // P0
        B(0, m_Order * nV) = 1.0;

        return B;
    }
    const Eigen::MatrixXd V2D::G0_Impl() const
    {
        const int nk = mnl::PSpace2D::SpaceDim(m_Order);
        Eigen::MatrixXd G = Eigen::MatrixXd::Zero(nk, nk);
        for (int alpha = 0; alpha < nk; ++alpha) {
            G(alpha, alpha) = SMIntegral(mnl::PSpace2D::Product(alpha, alpha));
            for (int beta = alpha + 1; beta < nk; ++beta)
                G(alpha, beta) = G(beta, alpha) = SMIntegral(mnl::PSpace2D::Product(alpha, beta));
        }

        return G;
    }
    const Eigen::MatrixXd V2D::B0_Impl() const
    {
        const int nV = (int) m_Polygon.size();
        const int nInner = mnl::PSpace2D::SpaceDim(m_Order - 2);
        const int nDOF = m_Order * nV + nInner;
        const int nk = mnl::PSpace2D::SpaceDim(m_Order);
        Eigen::MatrixXd B = G0() * PiGrad();
        B.block(0, 0, nInner, nDOF).setZero();
        B.block(0, m_Order * nV, nInner, nInner) = MomentFactor() * Area();
        return B;
    }
}