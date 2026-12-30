#include "SE2V2D.h"

#include <mnl/include/mnl.hpp>
#include <mnl/include/pnl.hpp>
#include <mnl/include/glq.hpp>
#include <ptp/ptp/src/ptp.h>
#include <Eigen/Eigen/Dense>

#include "ves_internal.h"

namespace ves {
    SE2V2D::SE2V2D(const std::vector<Eigen::Vector2d> &polygon, const int order, const int gradOrder, const int maxMonomialOrder, const ElementOptions& options)
        : m_Polygon{polygon}, m_Order{order}, m_InvDiameter{pow(ptp::Polygon2D::Diameter(polygon), -1.0)}, m_Options{options}
    {
        // Centroid
        std::vector<double> integrals = ptp::Polygon2D::MonomialIntegrals(m_Polygon, 1);
        m_Centroid = Eigen::Vector2d(integrals[1], integrals[2]) / integrals[0];
        m_BasisTransform = ComputeBasisTransform(m_Polygon, m_Centroid, m_Options.basis);
        
        // Grad Order
        m_GradOrder = (gradOrder > -1 ? gradOrder : StabFreeGradOrder());
        
        // Inner Order
        m_ConcavityOrder = CheckConcavity();
        m_InnerOrder = std::max(-1, m_GradOrder - 1 - (int)ptp::Polygon2D::UniqueSides(m_Polygon).size() + m_ConcavityOrder);
        
        // Integrals
        m_SMIntegrals = ScaledMonomialIntegrals(std::max(maxMonomialOrder, RequiredMonomialOrder()));
        
        Init();
    }
    void SE2V2D::InitSerendipity()
    {
        bool PiS_OK = false;
        const int nl1 = mnl::PSpace2D::SpaceDim(m_GradOrder - 1);
        do {
            const Eigen::MatrixXd D = D_Impl();    
            const Eigen::MatrixXd DT = D.transpose();
            const auto qr = (DT * D).fullPivHouseholderQr();
            const auto r = qr.rank();
            PiS_OK = (r == nl1);
            if (!PiS_OK) {
                // Singularity in Serendipity projection required additional internal degrees of freedom
                ++m_InnerOrder;
                // which may need integrals of higher order
                if (m_SMIntegrals.size() < (size_t)mnl::PSpace2D::SpaceDim(RequiredMonomialOrder()))
                    m_SMIntegrals = ScaledMonomialIntegrals(RequiredMonomialOrder());
            }
            else
                m_PiS = qr.solve(DT);
        }
        while (!PiS_OK);
    }
    void SE2V2D::Init()
    {
        InitSerendipity();
        
        const Eigen::MatrixXd G0D = G0D_Impl();
        const auto [B0Dx, B0Dy] = B0D_Impl();
        const auto G0DSolver = G0D.lu();
        m_Pi0Dx = G0DSolver.solve(B0Dx);
        m_Pi0Dy = G0DSolver.solve(B0Dy);
    }
    const int SE2V2D::SFGradOrder() const
    {
        return m_GradOrder;
    }
    const int SE2V2D::InnerOrder() const
    {
        return m_InnerOrder;
    }
    const double SE2V2D::Area() const
    {
        return SMIntegral(0);
    }
    const Eigen::Vector2d SE2V2D::Centroid() const
    {
        return m_Centroid;
    }
    const double SE2V2D::InverseDiameter() const
    {
        return m_InvDiameter;
    }
    const Eigen::MatrixXd SE2V2D::D() const
    {
        return D_Impl();
    }
    const Eigen::MatrixXd SE2V2D::PiS() const
    {
        return m_PiS;
    }
    const Eigen::MatrixXd SE2V2D::Pi0() const
    {
        const Eigen::MatrixXd DT = D_Impl().leftCols(mnl::PSpace2D::SpaceDim(m_Order)).transpose();
        return (DT * DT.transpose()).lu().solve(DT);
    }
    const Eigen::MatrixXd SE2V2D::Pi0Dx() const
    {
        return m_Pi0Dx;
    }
    const Eigen::MatrixXd SE2V2D::Pi0Dy() const
    {
        return m_Pi0Dy;
    }
    const double SE2V2D::SM(const int alpha, const Eigen::Vector2d &pos) const
    {
        if (alpha == -1)
            return 0.0;
        if (alpha == 0)
            return 1.0;
        const Eigen::Vector2d scaledPos = ScaledCoord(pos);
        return _pow(scaledPos(0), mnl::PSpace2D::Exponent(alpha, 0)) * _pow(scaledPos(1), mnl::PSpace2D::Exponent(alpha, 1));
    }
    const double SE2V2D::SMIntegral(const int alpha) const
    {
        if (alpha < 0)
            return 0.0;
        return m_SMIntegrals[(size_t) alpha];
    }
    const double *SE2V2D::IntegralData() const
    {
        return m_SMIntegrals.data();
    }
    const Eigen::Matrix2d SE2V2D::BasisTransform() const
    {
        return m_BasisTransform;
    }
    const Eigen::MatrixXd SE2V2D::MomentFactor() const
    {
        const int nInner = mnl::PSpace2D::SpaceDim(m_InnerOrder);
        Eigen::MatrixXd mass(nInner, nInner);
        for (int alpha = 0; alpha < nInner; ++alpha)
            for (int beta = 0; beta < nInner; ++beta)
                mass(alpha, beta) = SMIntegral(mnl::PSpace2D::Product(alpha, beta));
        return ComputeMomentFactor(mass, m_Options.moments);
    }
    const Eigen::Vector2d SE2V2D::ScaledCoord(const Eigen::Vector2d &pos) const
    {
        return m_BasisTransform * (pos - m_Centroid);
    }
    const std::vector<double> SE2V2D::ScaledMonomialIntegrals(const int maxOrder) const
    {
        // Get scaled version of polygon
        std::vector<Eigen::Vector2d> scaledPoints(m_Polygon.size());
        std::transform(m_Polygon.cbegin(), m_Polygon.cend(), scaledPoints.begin(), [this](const auto& pt) { return this->ScaledCoord(pt); }); // 
        
        // Compute integrals
        std::vector<double> Integrals = ptp::Polygon2D::MonomialIntegrals(scaledPoints, maxOrder);
        
        // Adjust jacobian
        const double jacobian = 1. / m_BasisTransform.determinant();
        std::transform(Integrals.begin(), Integrals.end(), Integrals.begin(), [&jacobian](double integral){ return integral * jacobian; });
        
        return Integrals;
    }
    const Eigen::MatrixXd SE2V2D::D_Impl() const
    {
        const int nv = (int) m_Polygon.size();
        const bool convex = m_ConcavityFunction.empty();
        const int nInner = mnl::PSpace2D::SpaceDim(m_InnerOrder);
        const int nDof = m_Order * nv + (convex ? nInner : 2 * nInner);
        // The Serendipity projector has to supply moments up to order m_GradOrder - 1
        const int nl1 = mnl::PSpace2D::SpaceDim(m_GradOrder - 1); // m_GradOrder - 1 >= m_Order by

        Eigen::MatrixXd D = Eigen::MatrixXd::Zero(nDof, nl1);

        const auto eNodePos = ves::EdgeNodePositions(m_Order);
        D.block(0, 0, m_Order * nv, 1) = Eigen::VectorXd::Ones(m_Order * nv); // Case for alpha = 0 treated separately 
        for (int v = 0; v < nv; ++v) {
            Eigen::Vector2d startScaledPos = ScaledCoord(m_Polygon[v]);
            Eigen::Vector2d endScaledPos = ScaledCoord(m_Polygon[(v + 1) % nv]);
            for (int alpha = 1; alpha < nl1; ++alpha)
                D(v, alpha) = _pow(startScaledPos(0), mnl::PSpace2D::Exponent(alpha, 0)) * _pow(startScaledPos(1), mnl::PSpace2D::Exponent(alpha, 1));
            for (int i = 0; i < m_Order - 1; ++i) {
                Eigen::Vector2d edgeScaledPos = (1. - eNodePos[i]) * startScaledPos + eNodePos[i] * endScaledPos;
                for (int alpha = 1; alpha < nl1; ++alpha)
                    D(nv + (m_Order - 1) * v + i, alpha) = _pow(edgeScaledPos(0), mnl::PSpace2D::Exponent(alpha, 0)) * _pow(edgeScaledPos(1), mnl::PSpace2D::Exponent(alpha, 1));
            }
        }

        if (m_InnerOrder == -1)
            return D;

        // Laplacian term if internal DOFs exist
        // The moments are divided by the area, as in V2D, so that D does not depend on the size of the element.
        const double invArea = 1. / Area();
        for (size_t beta{}; beta < nInner; ++beta) {
            for (size_t alpha{}; alpha < nl1; ++alpha) {
                D(m_Order * nv + beta, alpha) += SMIntegral(mnl::PSpace2D::Product(alpha, beta)) * invArea;
            }
        }

        const bool orthonormal = m_Options.moments == InternalMoments::Orthonormal;
        const Eigen::MatrixXd momentFactor = MomentFactor();
        if (orthonormal)
            D.middleRows(m_Order * nv, nInner) = momentFactor.triangularView<Eigen::Lower>().solve(D.middleRows(m_Order * nv, nInner)).eval();

        if (convex)
            return D;

        for (size_t beta{}; beta < nInner; ++beta) 
            for (size_t alpha{}; alpha < nl1; ++alpha) 
                for (const auto& [index, val] : m_ConcavityFunction)
                    D(m_Order * nv + nInner + beta, alpha) += SMIntegral(mnl::PSpace2D::Product(mnl::PSpace2D::Product(alpha, beta), index)) * val * invArea;

        if (orthonormal) // The second set of moments uses the same polynomials
            D.bottomRows(nInner) = momentFactor.triangularView<Eigen::Lower>().solve(D.bottomRows(nInner)).eval();

        return D;
    }
    const Eigen::MatrixXd SE2V2D::G0D_Impl() const
    {
        const int nl = mnl::PSpace2D::SpaceDim(m_GradOrder);
        Eigen::MatrixXd G0 = Eigen::MatrixXd::Zero(nl, nl);
        for (int alpha{}; alpha < nl; ++alpha) {
            G0(alpha, alpha) = SMIntegral(mnl::PSpace2D::Product(alpha, alpha));
            for (int beta = alpha + 1; beta < nl; ++beta)
                G0(alpha, beta) = G0(beta, alpha) = SMIntegral(mnl::PSpace2D::Product(beta, alpha));   
        }
        return G0;
    }
    const std::array<Eigen::MatrixXd, 2> SE2V2D::B0D_Impl() const
    {
        const int nkD = mnl::PSpace2D::SpaceDim(m_GradOrder);
        const int nv = (int) m_Polygon.size();
        const int nInner = mnl::PSpace2D::SpaceDim(m_InnerOrder);
        // Concave polygons have a second set of internal DOFs (see D_Impl). It only contributes through the Serendipity projector.
        const int nDof = m_Order * nv + (m_ConcavityFunction.empty() ? nInner : 2 * nInner);
        Eigen::MatrixXd B0Dx = Eigen::MatrixXd::Zero(nkD, nDof);
        Eigen::MatrixXd B0Dy = Eigen::MatrixXd::Zero(nkD, nDof);

        // Boundary term
        const auto lobattoPositions = LobattoNodePositions(m_Order);
        const size_t nEdgePoints = lobattoPositions.size() - 2;
        const int n = int(ceilf(0.5f * float(m_Order + m_GradOrder + 1)));
        const auto quadrature = mnl::GaussLegendreRN(n);
        std::vector<double> edgeValues(nEdgePoints);
        std::vector<size_t> edgeIndices(nEdgePoints);
        for (size_t start{}; start < nv; ++start) {
            const size_t end = (start + 1) % nv;

            for (size_t e = 0; e < nEdgePoints; ++e)
                edgeIndices[e] = nv + (m_Order - 1) * start + e;

            const Eigen::Vector2d weightedNormal =
                WeightedNormalFromLine(m_Polygon[start], m_Polygon[end]); // normal * length

            for (const auto& [xsi, weight] : quadrature) {
                const Eigen::Vector2d pos = (1. - xsi) * m_Polygon[start] + xsi * m_Polygon[end];
                const double startValue = LagrangePolynomialEvaluation(lobattoPositions, 0, xsi),
                    endValue = LagrangePolynomialEvaluation(lobattoPositions, nEdgePoints + 1, xsi);
                for (size_t e = 0; e < nEdgePoints; ++e)
                    edgeValues[e] = LagrangePolynomialEvaluation(lobattoPositions, e + 1, xsi);

                for (int alpha = 0; alpha < nkD; ++alpha) {
                    const double alphaValue = SM(alpha, pos);
                    B0Dx(alpha, start) += alphaValue * startValue * weightedNormal(0) * weight;
                    B0Dy(alpha, start) += alphaValue * startValue * weightedNormal(1) * weight;
                    B0Dx(alpha, end) += alphaValue * endValue * weightedNormal(0) * weight;
                    B0Dy(alpha, end) += alphaValue * endValue * weightedNormal(1) * weight;
                    for (size_t e = 0; e < nEdgePoints; ++e) {
                        B0Dx(alpha, edgeIndices[e]) += alphaValue * edgeValues[e] * weightedNormal(0) * weight;
                        B0Dy(alpha, edgeIndices[e]) += alphaValue * edgeValues[e] * weightedNormal(1) * weight;
                    }
                }
            }
        }
        
        // Interior term (Laplacian)
        // This also exists for first order elements, because the derivatives are projected to order m_GradOrder > 0.

        // Contribution of the Serendipity projection
        for (int beta = nInner, nLaplacianSpace = mnl::PSpace2D::SpaceDim(m_GradOrder - 1); beta < nLaplacianSpace; ++beta) { // Works better this way
            // Integrals of the basis functions multiplied by the monomial of index beta
            Eigen::RowVectorXd aux = Eigen::RowVectorXd::Zero(nDof);
            for (int alpha{}, nk = mnl::PSpace2D::SpaceDim(m_Order); alpha < nk; ++alpha)
                aux += SMIntegral(mnl::PSpace2D::Product(beta, alpha)) * m_PiS.row(alpha);

            for (int j = 0; j < 2; ++j) { // Derivatives in scaled coordinates
                const int Id = mnl::PSpace2D::AD(beta, j);
                const int exponent = mnl::PSpace2D::Exponent(Id, j);
                B0Dx.row(Id) -= exponent * m_BasisTransform(j, 0) * aux;
                B0Dy.row(Id) -= exponent * m_BasisTransform(j, 1) * aux;
            }
        }
        
        if (m_InnerOrder < 0)
            return { B0Dx, B0Dy };

        // Contribution of internal DOFs (if existing)
        const int internal = m_Order * nv; // Index of the first internal DOF
        const Eigen::MatrixXd momentFactor = MomentFactor();
        for (int beta = 0; beta < std::min(nInner, mnl::PSpace2D::SpaceDim(m_GradOrder - 1)); ++beta) {
            for (int j = 0; j < 2; ++j) { // Derivatives in scaled coordinates
                const int Id = mnl::PSpace2D::AD(beta, j);
                const double derivative = Area() * mnl::PSpace2D::Exponent(Id, j);
                B0Dx.row(Id).segment(internal, nInner) -= derivative * m_BasisTransform(j, 0) * momentFactor.row(beta);
                B0Dy.row(Id).segment(internal, nInner) -= derivative * m_BasisTransform(j, 1) * momentFactor.row(beta);
            }
        }

        

        return { B0Dx, B0Dy };
    }
    const Eigen::MatrixXd SE2V2D::Pi0_Impl() const
    {
        const Eigen::MatrixXd D = D_Impl().topRows(mnl::PSpace2D::SpaceDim(m_Order));
        const Eigen::MatrixXd DT = D.transpose();
        return (DT * D).ldlt().solve(DT);
    }
    int SE2V2D::RequiredMonomialOrder() const
    {
        // G0D
        const int projectorOrder = 2 * m_GradOrder;
        if (m_InnerOrder < 0)
            return projectorOrder;
        // Internal DOFs in D
        return std::max(projectorOrder, m_GradOrder - 1 + m_InnerOrder + m_ConcavityOrder);
    }
    int SE2V2D::CheckConcavity()
    {
        auto RESides = ptp::Polygon2D::UniqueReentrantSides(m_Polygon);
        if (RESides.empty())
            return 0;

        mnl::pnl2D f;
        f.Terms[0] = 1.;
        f.Terms.reserve(mnl::PSpace2D::SpaceDim((int)RESides.size()));
        for (const auto& v : RESides) {
            mnl::pnl2D s;
            s.Terms.reserve(3);
            // The sides are given in global coordinates, a + b*x + c*y = 0, but the monomials are functions of the scaled ones.
            // Using a unit normal in scaled coordinates keeps the result independent of position and size.
            const Eigen::Vector2d normal(v[1], v[2]);
            const Eigen::Vector2d scaledNormal = m_BasisTransform.transpose().inverse() * normal;
            const double invNorm = 1. / scaledNormal.norm();
            s.Terms[0] = (v[0] + normal.dot(m_Centroid)) * invNorm;
            s.Terms[1] = scaledNormal[0] * invNorm;
            s.Terms[2] = scaledNormal[1] * invNorm;
            f *= s;
        }
        for (const auto& [key, val] : f.Terms)
            m_ConcavityFunction[key] = val;

        return (int)RESides.size();
    }
    int SE2V2D::StabFreeGradOrderEstimate(int nVertices, int order) const
    {
        return int(0.5 * ((int)m_Polygon.size() + 2 * m_Order - 5) + 1. - 1e-8);
    }
    int SE2V2D::StabFreeGradOrder() const
    {
        // m_Order + 1 is the one with no additional degrees of freedom
        // m_InnerOrder = std::max(-1, m_GradOrder - 1 - eta); - SE2V2D
        // m_InnerOrder = std::max(-1, m_Order - eta); - SV2D
        return std::max(m_Order + 1, StabFreeGradOrderEstimate((int) m_Polygon.size(), m_Order));
    }
}