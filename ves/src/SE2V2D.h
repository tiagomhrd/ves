#pragma once
#ifndef VES_SE2V2D
#define VES_SE2V2D
#include <Eigen/Eigen/Core>
#include "ElementOptions.h"
#include <unordered_map>

namespace ves {
    class SE2V2D {
    public:
        SE2V2D(const std::vector<Eigen::Vector2d>& polygon, 
             const int order, 
             const int gradOrder = -1, 
             const int maxMonomialOrder = -1,
             const ElementOptions& options = {});

        const int SFGradOrder() const;
        const int InnerOrder() const;

        // Auxiliar geometry functions
        const double            Area() const;
        const Eigen::Vector2d   Centroid() const;
        const double            InverseDiameter() const;

        // Matrix A of the scaled coordinates A * (x - centroid), i.e., the gradient of a monomial is A^T times its gradient in scaled coordinates.
        const Eigen::Matrix2d   BasisTransform() const;
        // Lower triangular L such that (monomial moments) = L * (internal DOFs). It is the identity unless the moments are orthonormal.
        const Eigen::MatrixXd   MomentFactor() const;

        // Main VEM structures for this formulation
        const Eigen::MatrixXd   D() const;
        
        const Eigen::MatrixXd   PiS() const; // Projects up to order m_GradOrder - 1
        const Eigen::MatrixXd   Pi0() const; // Projects up to order m_Order
        const Eigen::MatrixXd   Pi0Dx() const;
        const Eigen::MatrixXd   Pi0Dy() const;

        // Scaled Monomial functions
        const double            SM(const int alpha, const Eigen::Vector2d& pos) const; // Scaled monomial of index alpha evaluated at position pos
        const double            SMIntegral(const int alpha) const;                     // Integral of scaled monomial of index alpha over the polygon
        const double*           IntegralData() const;

    protected:
        void Init();
        void InitSerendipity();

        const Eigen::Vector2d ScaledCoord(const Eigen::Vector2d& pos) const;
        const std::vector<double> ScaledMonomialIntegrals(const int maxOrder) const;

        const Eigen::MatrixXd D_Impl() const;
        const Eigen::MatrixXd G0D_Impl() const;
        const std::array<Eigen::MatrixXd, 2> B0D_Impl() const;
        const Eigen::MatrixXd Pi0_Impl() const;

        int CheckConcavity();
        int RequiredMonomialOrder() const; // Highest order of the monomials integrated by the method matrices

        int StabFreeGradOrder() const;
        int StabFreeGradOrderEstimate(int nVertices, int order) const;

    protected:
        int m_Order;
        int m_InnerOrder; // Order up to which internal degrees of freedom have to exist.
        int m_GradOrder;  // Order of the projection of derivatives (related to self-stabilization)
        std::vector<Eigen::Vector2d> m_Polygon;

        // Scaled monomial related storage
        std::vector<double> m_SMIntegrals;
        Eigen::Vector2d m_Centroid;
        double m_InvDiameter;
        ElementOptions m_Options;
        Eigen::Matrix2d m_BasisTransform;

        // Polynomial resulting from the product of the unique boundary support lines that define the concavities
        std::unordered_map<int, double> m_ConcavityFunction;
        int m_ConcavityOrder; // Order of the polynomial above (number of unique reentrant sides)

        // Projector storage
        Eigen::MatrixXd m_Pi0Dx, m_Pi0Dy, m_PiS;
    };
}

#endif
