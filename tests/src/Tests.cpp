#include <iostream>
#include <memory>
#include <fstream>
#include <catch_amalgamated.hpp>
#include "ves.h"
#include "mnl/include/mnl.hpp"
#include "ptp/ptp/src/ptp.h"
#include "Eigen/Eigen/Geometry"

#ifndef M_PI
    #define M_PI 3.14159265358979323846
#endif

const double tol = 1e-6;
TEST_CASE("HHGTVEM Examples") {
    SECTION("Square"){
		std::vector<Eigen::Vector2d> poly;
		poly.reserve(4);
		poly.emplace_back(0., 0.);
		poly.emplace_back(1., 0.);
		poly.emplace_back(1., 1.);
		poly.emplace_back(0., 1.);

		const double d = sqrt(2.);

		SECTION("k=1"){
			const ves::V2D VE(poly, 1);

			SECTION("B"){
				Eigen::MatrixXd refB(3, 4);
				refB << 1, 1, 1, 1,
						-d, d, d,-d,
						-d,-d, d, d;
				refB *= .25;

				const Eigen::MatrixXd B = VE.BGrad();
				REQUIRE_THAT((B - refB).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}

			SECTION("D"){
				Eigen::MatrixXd refD(4, 3);
				refD << 4.,-d,-d,
						4., d,-d,
						4., d, d,
						4.,-d, d; 
				refD *= .25;

				const Eigen::MatrixXd D = VE.D();
				REQUIRE_THAT((D - refD).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}

			SECTION("G"){
				Eigen::MatrixXd refG(3, 3);
				refG << 2., 0., 0.,
						0., 1., 0.,
						0., 0., 1.;
				refG *= .5;

				const Eigen::MatrixXd G = VE.GGrad();
				REQUIRE_THAT((G - refG).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}
		}
		SECTION("k=2"){
			const ves::V2D VE(poly, 2);

			SECTION("B"){
				Eigen::MatrixXd refB(6, 9);
				refB <<  0, 0, 0, 0,   0,   0,   0,   0, 12,
						-d, d, d,-d,   0, 4*d,   0,-4*d,  0,
						-d,-d, d, d,-4*d,   0, 4*d,   0,  0,
						 1, 1, 1, 1,   0,   4,   0,   4,-12,
						 1,-1, 1,-1,   0,   0,   0,   0,  0,
						 1, 1, 1, 1,   4,   0,   4,   0,-12;
				refB /= 12.;

				const Eigen::MatrixXd B = VE.BGrad();
				REQUIRE_THAT((B - refB).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}

			SECTION("D"){
				Eigen::MatrixXd refD(9, 6);
				refD << 24,-6.*d,-6.*d, 3, 3, 3,
						24, 6.*d,-6.*d, 3,-3, 3,
						24, 6.*d, 6.*d, 3, 3, 3,
						24,-6.*d, 6.*d, 3,-3, 3,
						24,    0,-6.*d, 0, 0, 3,
						24, 6.*d,    0, 3, 0, 0,
						24,    0, 6.*d, 0, 0, 3,
						24,-6.*d,    0, 3, 0, 0,
						24,    0,    0, 1, 0, 1; 
				refD /= 24.;

				const Eigen::MatrixXd D = VE.D();
				REQUIRE_THAT((D - refD).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}

			SECTION("G"){
				Eigen::MatrixXd refG(6, 6);
				refG << 24,  0,  0, 1, 0, 1,
						 0, 12,  0, 0, 0, 0,
						 0,  0, 12, 0, 0, 0,
						 0,  0,  0, 2, 0, 0,
						 0,  0,  0, 0, 1, 0,
						 0,  0,  0, 0, 0, 2;
				refG /= 24.;

				const Eigen::MatrixXd G = VE.GGrad();
				REQUIRE_THAT((G - refG).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}
		}
	}
	SECTION("Pentagon"){
		std::vector<Eigen::Vector2d> poly;
		poly.reserve(5);
		poly.emplace_back(0., 0.);
		poly.emplace_back(3., 0.);
		poly.emplace_back(3., 2.);
		poly.emplace_back(1.5, 4.);
		poly.emplace_back(0., 4.);

		SECTION("k=1"){
			const ves::V2D VE(poly, 1);

			SECTION("B"){
				Eigen::MatrixXd refB(3, 5);
				refB << 4, 4, 4, 4, 4,
					   -8, 4, 8, 4,-8,
					   -6,-6, 3, 6, 3;
				refB /= 20.;

				const Eigen::MatrixXd B = VE.BGrad();
				REQUIRE_THAT((B - refB).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}

			SECTION("D"){
				Eigen::MatrixXd refD(5, 3);
				refD << 1470,-399,-532,
						1470, 483,-532,
						1470, 483,  56,
						1470,  42, 644,
						1470,-399, 644;
				refD /= 1470.;

				const Eigen::MatrixXd D = VE.D();
				REQUIRE_THAT((D - refD).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}

			SECTION("G"){
				Eigen::MatrixXd refG(3, 3);
				refG << 1050,  30,  40,
						   0, 441,   0,
						   0,   0, 441;
				refG /= 1050.;

				const Eigen::MatrixXd G = VE.GGrad();
				REQUIRE_THAT((G - refG).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}
		}
		SECTION("k=2"){
			const ves::V2D VE(poly, 2);

			SECTION("B"){
				Eigen::MatrixXd refB(6, 11);
				refB <<      0,     0,     0,     0,      0,     0,     0,     0,     0,      0,  88200,
						-11760,  5880, 11760,  5880, -11760,     0, 23520, 23520,     0, -47040,      0,
					     -8820, -8820,  4410,  8820,   4410,-35280,     0, 17640, 17640,      0,      0,
						  6384,  3864,  7728,   336,   6384,     0, 15456,  8400,     0,  25536, -74088,
						  6650, -5026,  1897,  2828,  -6349, -1008, -3808,  8750, -2142,  -1792,      0,
						  6384,  6384,   336,  7728,   3864, 25536,     0,  8400, 15456,      0, -74088;
				refB /= 88200.;

				const Eigen::MatrixXd B = VE.BGrad();
				REQUIRE_THAT((B - refB).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}

			SECTION("D"){
				Eigen::MatrixXd refD(11, 6);
				refD << 176400, -47880, -63840, 12996,  17328, 23104,
						176400,  57960, -63840, 19044, -20976, 23104,
						176400,  57960,   6720, 19044,   2208,   256,
						176400,   5040,  77280,   144,   2208, 33856,
						176400, -47880,  77280, 12996, -20976, 33856,
						176400,   5040, -63840,   144,  -1824, 23104,
						176400,  57960, -28560, 19044,  -9384,  4624,
						176400,  31500,  42000,  5625,   7500, 10000,
						176400, -21420,  77280,  2601,  -9384, 33856,
						176400, -47880,   6720, 12996,  -1824,   256,
						176400,      0,      0,  4770,  -1452,  8480;
				refD /= 176400.;

				const Eigen::MatrixXd D = VE.D();
				REQUIRE_THAT((D - refD).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}

			SECTION("G"){
				Eigen::MatrixXd refG(6, 6);
				refG << 4410000,       0,       0, 119250, -36300, 212000,
						      0, 1852200,       0,      0,      0,      0, 
						      0,       0, 1852200,      0,      0,      0,
							  0,       0,       0, 200340, -30492,      0,
							  0,       0,       0, -30492, 139125, -30492,
							  0,       0,       0,      0, -30492, 356160;
				refG /= 4410000.;

				const Eigen::MatrixXd G = VE.GGrad();
				const Eigen::MatrixXd difG = (G - refG);
				REQUIRE_THAT((G - refG).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}
		}
	}
}

/* Auxiliar function to generate regular polygons of unit area */
static std::vector<Eigen::Vector2d> regularPolygon(const int nv) {
	std::vector<Eigen::Vector2d> polygon;
	polygon.reserve(nv);
	const double halfTheta = M_PI / nv;
	const double r = pow(nv * sin(2. * halfTheta) * .5, -.5);
	for (int i{}; i < nv; ++i)
		polygon.emplace_back(r * cos(2 * i * halfTheta), r * sin(2 * i * halfTheta));
	return polygon;
}

TEST_CASE("2D Independence of Element Size") {
	// Order 4 on a square has internal degrees of freedom
	const int k = 4;
	const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(mnl::PSpace2D::SpaceDim(k), mnl::PSpace2D::SpaceDim(k));
	const std::vector<Eigen::Vector2d> square{{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}};
	const ves::SV2D refSV(square, k);
	const ves::SE2V2D refSE(square, k);
	for (const double size : {1e-3, 1e-2, 1e2}) {
		auto poly = square;
		for (auto& point : poly)
			point *= size;
		const ves::SV2D SV(poly, k);
		const ves::SE2V2D SE(poly, k);
		CHECK_THAT((SV.D() - refSV.D()).norm(), Catch::Matchers::WithinAbs(0.0, tol));
		CHECK_THAT((SE.D() - refSE.D()).norm(), Catch::Matchers::WithinAbs(0.0, tol));
		CHECK_THAT((SV.PiS() * SV.D() - I).norm(), Catch::Matchers::WithinAbs(0.0, tol));
		CHECK_THAT((SE.PiS() * SE.D() - I).norm(), Catch::Matchers::WithinAbs(0.0, tol));
		// Derivatives scale with the inverse of the size
		CHECK_THAT((SV.Pi0Dx() * size - refSV.Pi0Dx()).norm(), Catch::Matchers::WithinAbs(0.0, tol));
		CHECK_THAT((SE.Pi0Dx() * size - refSE.Pi0Dx()).norm(), Catch::Matchers::WithinAbs(0.0, 1e-5));
	}
}

// Given order and diameter, this returns a (n_{k-1} x nk, with k = order) matrix containing the monomial coordinates for the dx derivatives
const Eigen::MatrixXd DxD(const int order, const double invDiameter){
	const int nk = mnl::PSpace2D::SpaceDim(order), nk1 = mnl::PSpace2D::SpaceDim(order - 1);
	Eigen::MatrixXd DxD = Eigen::MatrixXd::Zero(nk, nk1);
	for (int alpha = 1; alpha < nk; ++alpha){
		const int alphaDx = mnl::PSpace2D::D(alpha, 0);
		if (alphaDx != -1)
			DxD(alpha, alphaDx) = mnl::PSpace2D::Exponent(alpha, 0);
	}
	return DxD * invDiameter;
}

const Eigen::MatrixXd DyD(const int order, const double invDiameter){
	const int nk = mnl::PSpace2D::SpaceDim(order), nk1 = mnl::PSpace2D::SpaceDim(order - 1);
	Eigen::MatrixXd DyD = Eigen::MatrixXd::Zero(nk, nk1);
	for (int alpha = 2; alpha < nk; ++alpha){
		const int alphaDy = mnl::PSpace2D::D(alpha, 1);
		if (alphaDy != -1)
			DyD(alpha, alphaDy) = mnl::PSpace2D::Exponent(alpha, 1);
	}
	return DyD * invDiameter;
}

TEST_CASE("SE2V2D First Order Derivatives") {
	for (int nv = 3; nv <= 10; ++nv) {
		SECTION(std::to_string(nv) + "-gon") {
			const ves::SE2V2D VE(regularPolygon(nv), 1);
			const Eigen::MatrixXd D = VE.D().leftCols(3);
			Eigen::MatrixXd refX = Eigen::MatrixXd::Zero(VE.Pi0Dx().rows(), 3), refY = refX;
			refX(0, 1) = refY(0, 2) = VE.InverseDiameter();
			REQUIRE_THAT((VE.Pi0Dx() * D - refX).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			REQUIRE_THAT((VE.Pi0Dy() * D - refY).norm(), Catch::Matchers::WithinAbs(0.0, tol));
		}
	}
}

TEST_CASE("2D Polynomial Endomorphism") {
	std::stringstream ss;
	const int maxNumberSides = 10;
	const int maxOrder = 3;
	for (int nv = 3; nv <= maxNumberSides; ++nv) {
		ss << nv << "-gon"; 
		SECTION(ss.str()) {
			std::stringstream vss;
			auto poly = regularPolygon(nv);
			const double invDiameter = pow(ptp::Polygon2D::Diameter(poly), -1.);

			for (int k = 2; k <= maxOrder; ++k){
				vss << "V2D PiGrad and Pi0 k=" << k;
				const int nk = mnl::PSpace2D::SpaceDim(k);
				SECTION(vss.str()){
					ves::V2D VE(poly, k);
					const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nk, nk);
					const Eigen::MatrixXd D = VE.D();
					const Eigen::MatrixXd PiGrad = VE.PiGrad();
					const Eigen::MatrixXd Pi0 = VE.Pi0();

					const Eigen::MatrixXd respg = PiGrad * D - I;
					const double respgnorm = respg.norm();
					INFO("respg norm = " << respgnorm);

					const Eigen::MatrixXd resp0 = Pi0 * D - I;
					const double resp0norm = resp0.norm();
					INFO("resp0 norm = " << resp0norm);

					REQUIRE_THAT(respgnorm, Catch::Matchers::WithinAbs(0.0, tol)); 
					REQUIRE_THAT(resp0norm, Catch::Matchers::WithinAbs(0.0, tol)); 
				}
				vss.str("");

				vss << "SV2D Pi0 k=" << k;
				SECTION(vss.str()){
					ves::SV2D VE(poly, k);
					const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nk, nk);
					const Eigen::MatrixXd D = VE.D();

					const Eigen::MatrixXd Pi0 = VE.Pi0();
					const Eigen::MatrixXd res0 = Pi0 * D - I;
					const double res0norm = res0.norm();
					INFO("res0 norm = " << res0norm);
					
					const Eigen::MatrixXd Pi0Dx = VE.Pi0Dx();
					const Eigen::MatrixXd dxD = DxD(k, invDiameter);
					const Eigen::MatrixXd resx = Pi0Dx * D - dxD.transpose();
					const double resxnorm = resx.norm();
					INFO("resx norm = " << resxnorm);
					
					const Eigen::MatrixXd Pi0Dy = VE.Pi0Dy();
					const Eigen::MatrixXd dyD = DyD(k, invDiameter);
					const Eigen::MatrixXd resy = Pi0Dy * D - dyD.transpose();
					const double resynorm = resy.norm();
					INFO("resy norm = " << resynorm);
					
					
					REQUIRE_THAT(res0norm, Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(resxnorm, Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(resynorm, Catch::Matchers::WithinAbs(0.0, tol));

				}
				vss.str("");

				vss << "SE2V2D Pi0 k=" << k;
				SECTION(vss.str()) {
					
					ves::SE2V2D VE(poly, k);
					const int l = VE.SFGradOrder();
					INFO("l = " << l);
					const int kInner = VE.InnerOrder();
					INFO("kInner = " << kInner);

					// Check Pi0 projector of order k
					const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nk, nk);
					const Eigen::MatrixXd D = VE.D().leftCols(nk);
					const Eigen::MatrixXd Pi0 = VE.Pi0();
					const Eigen::MatrixXd respi0 = Pi0 * D - I;
					const double respi0norm = respi0.norm();
					INFO("respi0 norm = " << respi0norm);

					// Check PiS projector of order l-1
					const int nl = mnl::PSpace2D::SpaceDim(l);
					const int nl1 = mnl::PSpace2D::SpaceDim(l-1);
					const Eigen::MatrixXd PiS = VE.PiS();
					const Eigen::MatrixXd Dl = VE.D();
					const Eigen::MatrixXd respis = PiS * Dl - Eigen::MatrixXd::Identity(nl1, nl1);
					const double respisnorm = respis.norm();
					INFO("respis norm = " << respisnorm);
					
					// Check Pi0Dx projector of order l
					const Eigen::MatrixXd Pi0Dx = VE.Pi0Dx();
					const int nk1 = mnl::PSpace2D::SpaceDim(k - 1);
					const Eigen::MatrixXd dxDT = [&nk, &nl, &nk1, &invDiameter, &k]() {
						Eigen::MatrixXd dxd = Eigen::MatrixXd::Zero(nl, nk);
						dxd.block(0, 0, nk1, nk) = DxD(k, invDiameter).transpose();
						return dxd;
					}();
					const Eigen::MatrixXd resx = Pi0Dx * D - dxDT;
					const double resxnorm = resx.norm();
					INFO("resx norm = " << resxnorm);
					
					// Check Pi0Dy projector of order l
					const Eigen::MatrixXd Pi0Dy = VE.Pi0Dy();
					const Eigen::MatrixXd dyDT = [&nk, &nl, &nk1, &invDiameter, &k]() {
						Eigen::MatrixXd dyd = Eigen::MatrixXd::Zero(nl, nk);
						dyd.block(0, 0, nk1, nk) = DyD(k, invDiameter).transpose();
						return dyd;
					}();
					const Eigen::MatrixXd resy = Pi0Dy * D - dyDT;
					const double resynorm = resy.norm();
					INFO("resy norm = " << resynorm);

					REQUIRE_THAT(respi0norm, Catch::Matchers::WithinAbs(0.0, tol));					
					REQUIRE_THAT(respisnorm, Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(resxnorm, Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(resynorm, Catch::Matchers::WithinAbs(0.0, tol));
				}
			}
		}
		ss.str("");
	}
}

TEST_CASE("2D Concave Polynomial Endomorphism") {
	const std::vector<std::pair<std::string, std::vector<Eigen::Vector2d>>> polygons{
		{"L-shape", {{0., 0.}, {2., 0.}, {2., 1.}, {1., 1.}, {1., 2.}, {0., 2.}}},
		{"Dart", {{0., 0.}, {1., .3}, {2., 0.}, {1., 1.5}}},
		{"Star", {{3., 0.}, {1., 1.}, {0., 3.}, {-1., 1.}, {-3., 0.}, {-1., -1.}, {0., -3.}, {1., -1.}}},
	};
	for (const auto& [name, basePolygon] : polygons) {
		for (int shifted = 0; shifted < 2; ++shifted) {
			auto poly = basePolygon;
			for (auto& point : poly)
				point += shifted * Eigen::Vector2d(5., 3.);
			for (int k = 2; k <= 4; ++k) {
				const int nk = mnl::PSpace2D::SpaceDim(k), nk1 = mnl::PSpace2D::SpaceDim(k - 1);
				const std::string label = name + (shifted ? " shifted" : "") + " k=" + std::to_string(k);
				SECTION("SV2D " + label) {
					const ves::SV2D VE(poly, k);
					const Eigen::MatrixXd D = VE.D();
					REQUIRE(VE.PiS().cols() == D.rows());
					REQUIRE(VE.Pi0Dx().cols() == D.rows());
					REQUIRE_THAT((VE.PiS() * D - Eigen::MatrixXd::Identity(nk, nk)).norm(), Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT((VE.Pi0Dx() * D - DxD(k, VE.InverseDiameter()).transpose()).norm(), Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT((VE.Pi0Dy() * D - DyD(k, VE.InverseDiameter()).transpose()).norm(), Catch::Matchers::WithinAbs(0.0, tol));
				}
				SECTION("SE2V2D " + label) {
					const ves::SE2V2D VE(poly, k);
					const Eigen::MatrixXd D = VE.D().leftCols(nk);
					REQUIRE(VE.Pi0Dx().cols() == D.rows());
					Eigen::MatrixXd refX = Eigen::MatrixXd::Zero(VE.Pi0Dx().rows(), nk), refY = refX;
					refX.topRows(nk1) = DxD(k, VE.InverseDiameter()).transpose();
					refY.topRows(nk1) = DyD(k, VE.InverseDiameter()).transpose();
					REQUIRE_THAT((VE.Pi0Dx() * D - refX).norm(), Catch::Matchers::WithinAbs(0.0, 1e-5));
					REQUIRE_THAT((VE.Pi0Dy() * D - refY).norm(), Catch::Matchers::WithinAbs(0.0, 1e-5));
				}
			}
		}
	}
}

struct Mesh {
	std::vector<ves::V3D_Face> Faces;
	std::vector<ves::V3D> Polyhedra;
};

const Mesh SoloTetrahedron(const int order = 1, const Eigen::Vector3d& translation = Eigen::Vector3d::Zero(), const Eigen::Matrix3d& rotation = Eigen::Matrix3d::Identity()) {
	Mesh m;
	std::vector<Eigen::Vector3d> Points;
	Points.reserve(4);
	Points.emplace_back(0., 0., 0.);
	Points.emplace_back(1., 0., 0.);
	Points.emplace_back(0., 1., 0.);
	Points.emplace_back(0., 0., 1.);

	for (auto& pt : Points)
		pt = rotation * pt + translation;

	std::array<std::vector<size_t>, 4> FaceIndices;
	FaceIndices[0] = {0, 2, 1};
	FaceIndices[1] = {0, 1, 3};
	FaceIndices[2] = {0, 3, 2};
	FaceIndices[3] = {1, 2, 3};

	m.Faces.reserve(FaceIndices.size());
	for (const auto faceIndices : FaceIndices){
		const auto vertices = ptp::Polygon3D::GetVertices(Points, faceIndices);
		ves::V3D_Face face(vertices, order);
		m.Faces.emplace_back(face);
	}

	std::vector<ves::V3D_Face*> tetfaces;
	tetfaces.reserve(m.Faces.size());
	for (auto& face : m.Faces)
		tetfaces.emplace_back(&face);

	m.Polyhedra.emplace_back(tetfaces, order);
	return m;
}

const Mesh SoloCube(const int order = 1, const Eigen::Vector3d& translation = Eigen::Vector3d::Zero(), const Eigen::Matrix3d& rotation = Eigen::Matrix3d::Identity()) {
	Mesh m;
	std::vector<Eigen::Vector3d> Points;
	Points.reserve(8);
	constexpr double halfside = .5;
	Points.emplace_back(-halfside, -halfside, -halfside);
	Points.emplace_back(+halfside, -halfside, -halfside);
	Points.emplace_back(+halfside, +halfside, -halfside);
	Points.emplace_back(-halfside, +halfside, -halfside);
	Points.emplace_back(-halfside, -halfside, +halfside);
	Points.emplace_back(+halfside, -halfside, +halfside);
	Points.emplace_back(+halfside, +halfside, +halfside);
	Points.emplace_back(-halfside, +halfside, +halfside);

	for (auto& pt : Points)
		pt = rotation * pt + translation;

	std::array<std::vector<size_t>, 6> FaceIndices;
	{
		size_t i = 0;
		FaceIndices[i++] = {0, 4, 7, 3};
		FaceIndices[i++] = {1, 2, 6, 5};
		FaceIndices[i++] = {0, 1, 5, 4};
		FaceIndices[i++] = {2, 3, 7, 6};
		FaceIndices[i++] = {0, 3, 2, 1};
		FaceIndices[i++] = {4, 5, 6, 7};
	}

	m.Faces.reserve(FaceIndices.size());
	for (const auto faceIndices : FaceIndices){
		const auto vertices = ptp::Polygon3D::GetVertices(Points, faceIndices);
		ves::V3D_Face face(vertices, order);
		m.Faces.emplace_back(face);
	}

	std::vector<ves::V3D_Face*> cubefaces;
	cubefaces.reserve(m.Faces.size());
	for (auto& face : m.Faces)
		cubefaces.emplace_back(&face);

	m.Polyhedra.emplace_back(cubefaces, order);
	return m;
}

TEST_CASE("3D Edge Nodes") {
	// From order 6, a tetrahedron has more nodes inside an edge than vertices
	const Mesh m = SoloTetrahedron(6);
	const Eigen::MatrixXd D = m.Polyhedra[0].D();
	const int nNodes = 4 + 6 * 5;
	for (int i = 0; i < nNodes; ++i)
		for (int j = 0; j < i; ++j) // Columns 1 to 3 are the scaled coordinates of the nodes
			REQUIRE((D.block(i, 1, 1, 3) - D.block(j, 1, 1, 3)).norm() > tol);
}

const Mesh SoloDodecahedron(const int order = 1, const Eigen::Vector3d& translation = Eigen::Vector3d::Zero(), const Eigen::Matrix3d& rotation = Eigen::Matrix3d::Identity()){
	Mesh m;
	std::vector<Eigen::Vector3d> Points;
	Points.reserve(20);
	Points.emplace_back(0.618033988749895, 0.85065080835204, -1.37638192047117);
	Points.emplace_back(-0.618033988749895, 0.85065080835204, -1.37638192047117);
	Points.emplace_back(1, 1.37638192047117, -0.324919696232906);
	Points.emplace_back(1, -0.324919696232906, -1.37638192047117);
	Points.emplace_back(-1, 1.37638192047117, -0.324919696232906);
	Points.emplace_back(-1, -0.324919696232906, -1.37638192047117);
	Points.emplace_back(0, 1.70130161670408, 0.324919696232907);
	Points.emplace_back(0, -1.05146222423827, -1.37638192047117);
	Points.emplace_back(1.61803398874989, 0.525731112119133, 0.324919696232906);
	Points.emplace_back(1.61803398874989, -0.525731112119133, -0.324919696232906);
	Points.emplace_back(-1.61803398874989, 0.525731112119133, 0.324919696232906);
	Points.emplace_back(-1.61803398874989, -0.525731112119133, -0.324919696232906);
	Points.emplace_back(0, 1.05146222423827, 1.37638192047117);
	Points.emplace_back(0, -1.70130161670408, -0.324919696232907);
	Points.emplace_back(1, 0.324919696232906, 1.37638192047117);
	Points.emplace_back(-1, 0.324919696232906, 1.37638192047117);
	Points.emplace_back(1, -1.37638192047117, 0.324919696232906);
	Points.emplace_back(-1, -1.37638192047117, 0.324919696232906);
	Points.emplace_back(0.618033988749895, -0.85065080835204, 1.37638192047117);
	Points.emplace_back(-0.618033988749895, -0.85065080835204, 1.37638192047117);

	for (auto& pt : Points)
		pt = rotation * pt + translation;

	std::array<std::vector<size_t>, 12> FaceIndices;
	{
		size_t i = 0;
		FaceIndices[i++] = { 0, 3, 7, 5, 1 };
		FaceIndices[i++] = { 0, 1, 4, 6, 2 };
		FaceIndices[i++] = { 0, 2, 8, 9, 3 };
		FaceIndices[i++] = { 1, 5, 11, 10, 4 };
		FaceIndices[i++] = { 5, 7, 13, 17, 11 };
		FaceIndices[i++] = { 3, 9, 16, 13, 7 };
		FaceIndices[i++] = { 2, 6, 12, 14, 8 };
		FaceIndices[i++] = { 4, 10, 15, 12, 6 };
		FaceIndices[i++] = { 10, 11, 17, 19, 15 };
		FaceIndices[i++] = { 8, 14, 18, 16, 9 };
		FaceIndices[i++] = { 13, 16, 18, 19, 17 };
		FaceIndices[i++] = { 12, 15, 19, 18, 14 };
	}

	m.Faces.reserve(FaceIndices.size());
	for (const auto faceIndices : FaceIndices){
		const auto vertices = ptp::Polygon3D::GetVertices(Points, faceIndices);
		ves::V3D_Face face(vertices, order);
		m.Faces.emplace_back(face);
	}

	std::vector<ves::V3D_Face*> faces;
	faces.reserve(m.Faces.size());
	for (auto& face : m.Faces)
		faces.emplace_back(&face);

	m.Polyhedra.emplace_back(faces, order);
	return m;

}

TEST_CASE("3D Shared Face") {
	// Two cubes with a common face at x = 1, whose normal points out of the first one.
	std::vector<Eigen::Vector3d> Points;
	for (int x = 0; x < 3; ++x) {
		Points.emplace_back(x, 0., 0.);
		Points.emplace_back(x, 1., 0.);
		Points.emplace_back(x, 1., 1.);
		Points.emplace_back(x, 0., 1.);
	}
	const std::vector<std::vector<size_t>> FaceIndices{
		{4, 5, 6, 7},
		{0, 3, 2, 1}, {0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4}, {3, 7, 6, 2},
		{8, 9, 10, 11}, {4, 8, 11, 7}, {5, 6, 10, 9}, {4, 5, 9, 8}, {7, 11, 10, 6}
	};
	for (int k = 1; k <= 2; ++k) {
		SECTION("k=" + std::to_string(k)) {
			std::vector<ves::V3D_Face> faces;
			faces.reserve(FaceIndices.size());
			for (const auto& indices : FaceIndices)
				faces.emplace_back(ptp::Polygon3D::GetVertices(Points, indices), k);

			const ves::V3D first({&faces[0], &faces[1], &faces[2], &faces[3], &faces[4], &faces[5]}, k);
			const ves::V3D second({&faces[0], &faces[6], &faces[7], &faces[8], &faces[9], &faces[10]}, k, {0});

			const int nuk = mnl::PSpace3D::SpaceDim(k);
			const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nuk, nuk);
			for (const auto* VE : {&first, &second}) {
				REQUIRE_THAT(VE->Volume(), Catch::Matchers::WithinAbs(1.0, tol));
				REQUIRE_THAT((VE->PiGrad() * VE->D() - I).norm(), Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT((VE->Pi0() * VE->D() - I).norm(), Catch::Matchers::WithinAbs(0.0, tol));
			}
		}
	}
}

TEST_CASE("3D Polynomial Endomorphism") {
	const int maxOrder = 5;
	// The systems solved for the projectors become ill-conditioned as the order increases, more so for the tetrahedron.
	const std::array<double, maxOrder + 1> tolerances{0., 1e-10, 1e-10, 1e-8, 1e-5, 1e-3};
	std::stringstream ss;
	for (int k = 1; k <= maxOrder; ++k){
		const double tol = tolerances[k];
		ss << "Cube k=" << k;
		SECTION(ss.str()){
			const Mesh m = SoloCube(k);
			const auto& VE = m.Polyhedra[0];
			const int nuk = mnl::PSpace3D::SpaceDim(k);
			const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nuk, nuk);
			const Eigen::MatrixXd D = VE.D();
			const Eigen::MatrixXd PiGrad = VE.PiGrad();
			const Eigen::MatrixXd Pi0 = VE.Pi0();
			const Eigen::MatrixXd respg = PiGrad * D - I;
			const double respgnorm = respg.norm();
			INFO("respg norm = " << respgnorm);

			const Eigen::MatrixXd resp0 = Pi0 * D - I;
			const double resp0norm = resp0.norm();
			INFO("resp0 norm = " << resp0norm);

			REQUIRE_THAT(respgnorm, Catch::Matchers::WithinAbs(0.0, tol)); 
			REQUIRE_THAT(resp0norm, Catch::Matchers::WithinAbs(0.0, tol)); 
		}
		ss.str("");
		ss << "Translated Cube k=" << k;
		SECTION(ss.str()){
			const Eigen::Vector3d translation(2., 2., 2.);
			const Mesh m = SoloCube(k, translation);
			const auto& VE = m.Polyhedra[0];
			const int nuk = mnl::PSpace3D::SpaceDim(k);
			const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nuk, nuk);
			const Eigen::MatrixXd D = VE.D();
			const Eigen::MatrixXd PiGrad = VE.PiGrad();
			const Eigen::MatrixXd Pi0 = VE.Pi0();
			const Eigen::MatrixXd respg = PiGrad * D - I;
			const double respgnorm = respg.norm();
			INFO("respg norm = " << respgnorm);

			const Eigen::MatrixXd resp0 = Pi0 * D - I;
			const double resp0norm = resp0.norm();
			INFO("resp0 norm = " << resp0norm);

			REQUIRE_THAT(respgnorm, Catch::Matchers::WithinAbs(0.0, tol)); 
			REQUIRE_THAT(resp0norm, Catch::Matchers::WithinAbs(0.0, tol)); 
		}
		ss.str("");
		ss << "Fully transformed Cube k=" << k;
		SECTION(ss.str()){
			const Eigen::Vector3d translation(2., 2., 2.);
			const Eigen::Matrix3d rotation = Eigen::AngleAxis(1./3., Eigen::Vector3d(1., 1., 1.).normalized()).toRotationMatrix();
			const Mesh m = SoloCube(k, translation, rotation);
			const auto& VE = m.Polyhedra[0];
			const int nuk = mnl::PSpace3D::SpaceDim(k);
			const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nuk, nuk);
			const Eigen::MatrixXd D = VE.D();
			const Eigen::MatrixXd PiGrad = VE.PiGrad();
			const Eigen::MatrixXd Pi0 = VE.Pi0();
			const Eigen::MatrixXd respg = PiGrad * D - I;
			const double respgnorm = respg.norm();
			INFO("respg norm = " << respgnorm);

			const Eigen::MatrixXd resp0 = Pi0 * D - I;
			const double resp0norm = resp0.norm();
			INFO("resp0 norm = " << resp0norm);

			REQUIRE_THAT(respgnorm, Catch::Matchers::WithinAbs(0.0, tol)); 
			REQUIRE_THAT(resp0norm, Catch::Matchers::WithinAbs(0.0, tol)); 
		}
		ss.str("");
		ss << "Tetrahedron k=" << k;
		SECTION(ss.str()) {
			const Mesh m = SoloTetrahedron(k);
			const auto& VE = m.Polyhedra[0];
			const int nuk = mnl::PSpace3D::SpaceDim(k);
			const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nuk, nuk);
			const Eigen::MatrixXd D = VE.D();
			const Eigen::MatrixXd PiGrad = VE.PiGrad();
			const Eigen::MatrixXd Pi0 = VE.Pi0();
			const Eigen::MatrixXd respg = PiGrad * D - I;
			const double respgnorm = respg.norm();
			INFO("respg norm = " << respgnorm);

			const Eigen::MatrixXd resp0 = Pi0 * D - I;
			const double resp0norm = resp0.norm();
			INFO("resp0 norm = " << resp0norm);

			REQUIRE_THAT(respgnorm, Catch::Matchers::WithinAbs(0.0, tol));
			REQUIRE_THAT(resp0norm, Catch::Matchers::WithinAbs(0.0, tol));
		}
		ss.str("");
		ss << "Fully Transformed Tetrahedron k=" << k;
		SECTION(ss.str()) {
			const Eigen::Vector3d translation(2., 2., 2.);
			const Eigen::Matrix3d rotation = Eigen::AngleAxis(1./3., Eigen::Vector3d(1., 1., 1.).normalized()).toRotationMatrix();
			const Mesh m = SoloTetrahedron(k, translation, rotation);
			const auto& VE = m.Polyhedra[0];
			const int nuk = mnl::PSpace3D::SpaceDim(k);
			const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nuk, nuk);
			const Eigen::MatrixXd D = VE.D();
			const Eigen::MatrixXd PiGrad = VE.PiGrad();
			const Eigen::MatrixXd Pi0 = VE.Pi0();
			const Eigen::MatrixXd respg = PiGrad * D - I;
			const double respgnorm = respg.norm();
			INFO("respg norm = " << respgnorm);

			const Eigen::MatrixXd resp0 = Pi0 * D - I;
			const double resp0norm = resp0.norm();
			INFO("resp0 norm = " << resp0norm);

			REQUIRE_THAT(respgnorm, Catch::Matchers::WithinAbs(0.0, tol));
			REQUIRE_THAT(resp0norm, Catch::Matchers::WithinAbs(0.0, tol));
		}
		ss.str("");
		ss << "Dodecahedron k=" << k;
		SECTION(ss.str()) {
			const Mesh m = SoloDodecahedron(k);
			const auto& VE = m.Polyhedra[0];
			const int nuk = mnl::PSpace3D::SpaceDim(k);
			const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nuk, nuk);
			const Eigen::MatrixXd D = VE.D();
			const Eigen::MatrixXd PiGrad = VE.PiGrad();
			const Eigen::MatrixXd Pi0 = VE.Pi0();
			const Eigen::MatrixXd respg = PiGrad * D - I;
			const double respgnorm = respg.norm();
			INFO("respg norm = " << respgnorm);

			const Eigen::MatrixXd resp0 = Pi0 * D - I;
			const double resp0norm = resp0.norm();
			INFO("resp0 norm = " << resp0norm);

			REQUIRE_THAT(respgnorm, Catch::Matchers::WithinAbs(0.0, tol));
			REQUIRE_THAT(resp0norm, Catch::Matchers::WithinAbs(0.0, tol));
		}
		ss.str("");
		ss << "Fully Transformed Dodecahedron k=" << k;
		SECTION(ss.str()) {
			const Eigen::Vector3d translation(2., 2., 2.);
			const Eigen::Matrix3d rotation = Eigen::AngleAxis(1./3., Eigen::Vector3d(1., 1., 1.).normalized()).toRotationMatrix();
			const Mesh m = SoloDodecahedron(k, translation, rotation);
			const auto& VE = m.Polyhedra[0];
			const int nuk = mnl::PSpace3D::SpaceDim(k);
			const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nuk, nuk);
			const Eigen::MatrixXd D = VE.D();
			const Eigen::MatrixXd PiGrad = VE.PiGrad();
			const Eigen::MatrixXd Pi0 = VE.Pi0();
			const Eigen::MatrixXd respg = PiGrad * D - I;
			const double respgnorm = respg.norm();
			INFO("respg norm = " << respgnorm);

			const Eigen::MatrixXd resp0 = Pi0 * D - I;
			const double resp0norm = resp0.norm();
			INFO("resp0 norm = " << resp0norm);

			REQUIRE_THAT(respgnorm, Catch::Matchers::WithinAbs(0.0, tol));
			REQUIRE_THAT(resp0norm, Catch::Matchers::WithinAbs(0.0, tol));
		}
		ss.str("");
	}
}

TEST_CASE("3D Unique Vertices") {
	// Boxes with sides that are powers of 10
	const std::vector<Eigen::Vector3d> boxes{{10., 1., 1.}, {1., 10., 1.}, {10., 10., 1.}, {100., 1., 1.}};
	const std::vector<std::vector<size_t>> FaceIndices{{0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4}, {2, 3, 7, 6}, {0, 3, 2, 1}, {4, 5, 6, 7}};
	for (const auto& sides : boxes) {
		const double a = sides[0], b = sides[1], c = sides[2];
		const std::vector<Eigen::Vector3d> Points{{0., 0., 0.}, {a, 0., 0.}, {a, b, 0.}, {0., b, 0.}, {0., 0., c}, {a, 0., c}, {a, b, c}, {0., b, c}};
		std::vector<ves::V3D_Face> faces;
		faces.reserve(FaceIndices.size());
		for (const auto& indices : FaceIndices)
			faces.emplace_back(ptp::Polygon3D::GetVertices(Points, indices), 1);
		const ves::V3D VE({&faces[0], &faces[1], &faces[2], &faces[3], &faces[4], &faces[5]}, 1);
		CHECK(VE.D().rows() == 8);
	}
}

TEST_CASE("3D Flat Tetrahedron") {
	// The L2 system is ill-conditioned enough here for a rank-revealing solver to drop valid pivots
	const int k = 4;
	const Eigen::Matrix3d flatten = Eigen::Vector3d(1., 1., 0.1).asDiagonal();
	const Mesh m = SoloTetrahedron(k, Eigen::Vector3d::Zero(), flatten);
	const auto& VE = m.Polyhedra[0];
	const int nuk = mnl::PSpace3D::SpaceDim(k);
	const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nuk, nuk);
	const Eigen::MatrixXd D = VE.D();
	CHECK_THAT((VE.PiGrad() * D - I).norm(), Catch::Matchers::WithinAbs(0.0, 1e-2));
	CHECK_THAT((VE.Pi0() * D - I).norm(), Catch::Matchers::WithinAbs(0.0, 1e-2));
}

const ves::ElementOptions inertial{ves::PolynomialBasis::InertialMonomials, ves::InternalMoments::Monomials};
const ves::ElementOptions orthonormal{ves::PolynomialBasis::ScaledMonomials, ves::InternalMoments::Orthonormal};
const ves::ElementOptions inertialOrthonormal{ves::PolynomialBasis::InertialMonomials, ves::InternalMoments::Orthonormal};
const std::vector<std::pair<std::string, ves::ElementOptions>> allOptions{
	{"scaled", {}}, {"inertial", inertial}, {"orthonormal", orthonormal}, {"inertial orthonormal", inertialOrthonormal}
};

// Values of the first nk monomials of an element at a set of points
template <typename Element, typename Point>
Eigen::MatrixXd MonomialValues(const Element& VE, const std::vector<Point>& points, const int nk) {
	Eigen::MatrixXd values(points.size(), nk);
	for (int i = 0; i < (int)points.size(); ++i)
		for (int alpha = 0; alpha < nk; ++alpha)
			values(i, alpha) = VE.SM(alpha, points[i]);
	return values;
}

// Matrix that converts the internal DOFs of an element to moments against the scaled monomials of a reference one
template <typename Element, typename Point>
Eigen::MatrixXd ToReferenceMoments(const Element& reference, const Element& VE, const std::vector<Point>& points, const int nInner) {
	if (nInner == 0)
		return Eigen::MatrixXd::Zero(0, 0);
	const Eigen::MatrixXd change = MonomialValues(VE, points, nInner).colPivHouseholderQr().solve(MonomialValues(reference, points, nInner));
	return change.transpose() * VE.MomentFactor();
}

const std::vector<Eigen::Vector2d> elongatedPolygon{{0., 0.}, {2., .5}, {2.6, 1.3}, {1.8, 1.7}, {.3, 1.1}};

std::vector<Eigen::Vector2d> SamplePoints2D() {
	std::vector<Eigen::Vector2d> points;
	for (int i = 0; i < 7; ++i)
		for (int j = 0; j < 7; ++j)
			points.emplace_back(i * .4, j * .25);
	return points;
}

TEST_CASE("2D Options Give the Same Projections") {
	const auto points = SamplePoints2D();
	for (int k = 1; k <= 4; ++k) {
		const int nk = mnl::PSpace2D::SpaceDim(k), nInner = mnl::PSpace2D::SpaceDim(k - 2);
		const ves::V2D reference(elongatedPolygon, k);
		const Eigen::MatrixXd P = MonomialValues(reference, points, nk);
		const int nDof = (int)reference.PiGrad().cols();
		for (const auto& [name, options] : allOptions) {
			SECTION("V2D " + name + " k=" + std::to_string(k)) {
				const ves::V2D VE(elongatedPolygon, k, -1, options);
				const Eigen::MatrixXd Q = MonomialValues(VE, points, nk);
				Eigen::MatrixXd T = Eigen::MatrixXd::Identity(nDof, nDof); // reference DOFs = T * DOFs
				T.bottomRightCorner(nInner, nInner) = ToReferenceMoments(reference, VE, points, nInner);
				CHECK((Q * VE.PiGrad() - P * reference.PiGrad() * T).norm() < tol);
				CHECK((Q * VE.Pi0() - P * reference.Pi0() * T).norm() < tol);
				const Eigen::MatrixXd K = VE.PiGrad().transpose() * VE.GGradTilde() * VE.PiGrad();
				const Eigen::MatrixXd KReference = reference.PiGrad().transpose() * reference.GGradTilde() * reference.PiGrad();
				CHECK((K - T.transpose() * KReference * T).norm() < tol);
			}
		}
	}
	// Without internal DOFs the serendipity elements have the same DOFs for every option
	for (int k = 1; k <= 3; ++k) {
		const ves::SV2D reference(elongatedPolygon, k);
		const ves::SE2V2D referenceSE(elongatedPolygon, k);
		REQUIRE(reference.InnerOrder() < 0);
		const int nk = mnl::PSpace2D::SpaceDim(k), nk1 = mnl::PSpace2D::SpaceDim(k - 1);
		const int nl = mnl::PSpace2D::SpaceDim(referenceSE.SFGradOrder());
		SECTION("SV2D and SE2V2D k=" + std::to_string(k)) {
			const ves::SV2D VE(elongatedPolygon, k, -1, inertial);
			CHECK((MonomialValues(VE, points, nk) * VE.PiS() - MonomialValues(reference, points, nk) * reference.PiS()).norm() < tol);
			CHECK((MonomialValues(VE, points, nk1) * VE.Pi0Dx() - MonomialValues(reference, points, nk1) * reference.Pi0Dx()).norm() < tol);
			CHECK((MonomialValues(VE, points, nk1) * VE.Pi0Dy() - MonomialValues(reference, points, nk1) * reference.Pi0Dy()).norm() < tol);
			if (referenceSE.InnerOrder() < 0) {
				const ves::SE2V2D SE(elongatedPolygon, k, -1, -1, inertial);
				REQUIRE(SE.InnerOrder() < 0);
				CHECK((MonomialValues(SE, points, nl) * SE.Pi0Dx() - MonomialValues(referenceSE, points, nl) * referenceSE.Pi0Dx()).norm() < tol);
				CHECK((MonomialValues(SE, points, nl) * SE.Pi0Dy() - MonomialValues(referenceSE, points, nl) * referenceSE.Pi0Dy()).norm() < tol);
			}
		}
	}
}

// Column alpha has the coefficients of the derivative of monomial alpha with respect to coordinate x
Eigen::MatrixXd DerivativeCoefficients(const Eigen::Matrix2d& transform, const int rows, const int cols, const int x) {
	Eigen::MatrixXd out = Eigen::MatrixXd::Zero(rows, cols);
	for (int alpha = 1; alpha < cols; ++alpha)
		for (int i = 0; i < 2; ++i)
			if (mnl::PSpace2D::Exponent(alpha, i) > 0)
				out(mnl::PSpace2D::D(alpha, i), alpha) += mnl::PSpace2D::Exponent(alpha, i) * transform(i, x);
	return out;
}

TEST_CASE("2D Options Polynomial Endomorphism") {
	const std::vector<std::pair<std::string, std::vector<Eigen::Vector2d>>> polygons{
		{"Triangle", {{0., 0.}, {2., .3}, {.5, 1.}}},
		{"Quadrilateral", {{5., 3.}, {8., 3.5}, {8.3, 4.6}, {4.8, 4.}}},
		{"L-shape", {{0., 0.}, {2., 0.}, {2., 1.}, {1., 1.}, {1., 2.}, {0., 2.}}},
		{"Dart", {{0., 0.}, {1., .3}, {2., 0.}, {1., 1.5}}},
	};
	for (const auto& [shape, poly] : polygons) {
		for (const auto& [name, options] : allOptions) {
			for (int k = 1; k <= 4; ++k) {
				const int nk = mnl::PSpace2D::SpaceDim(k);
				const std::string label = shape + " " + name + " k=" + std::to_string(k);
				const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nk, nk);
				SECTION("V2D " + label) {
					const ves::V2D VE(poly, k, -1, options);
					CHECK((VE.PiGrad() * VE.D() - I).norm() < tol);
					CHECK((VE.Pi0() * VE.D() - I).norm() < tol);
				}
				SECTION("SV2D " + label) {
					const ves::SV2D VE(poly, k, -1, options);
					const Eigen::MatrixXd D = VE.D();
					const int rows = (int)VE.Pi0Dx().rows();
					CHECK((VE.PiS() * D - I).norm() < tol);
					CHECK((VE.Pi0Dx() * D - DerivativeCoefficients(VE.BasisTransform(), rows, nk, 0)).norm() < tol);
					CHECK((VE.Pi0Dy() * D - DerivativeCoefficients(VE.BasisTransform(), rows, nk, 1)).norm() < tol);
				}
				SECTION("SE2V2D " + label) {
					const ves::SE2V2D VE(poly, k, -1, -1, options);
					const Eigen::MatrixXd D = VE.D().leftCols(nk);
					const int rows = (int)VE.Pi0Dx().rows();
					CHECK((VE.Pi0() * D - I).norm() < 1e-4);
					CHECK((VE.Pi0Dx() * D - DerivativeCoefficients(VE.BasisTransform(), rows, nk, 0)).norm() < 1e-4);
					CHECK((VE.Pi0Dy() * D - DerivativeCoefficients(VE.BasisTransform(), rows, nk, 1)).norm() < 1e-4);
				}
			}
		}
	}
}

TEST_CASE("2D Orthonormal Moments") {
	const int k = 5, nInner = mnl::PSpace2D::SpaceDim(k - 2);
	const ves::V2D VE(elongatedPolygon, k, -1, inertialOrthonormal);
	const Eigen::MatrixXd LInverse = VE.MomentFactor().inverse();
	const Eigen::MatrixXd mass = LInverse * VE.G0().topLeftCorner(nInner, nInner) * LInverse.transpose() / VE.Area();
	CHECK((mass - Eigen::MatrixXd::Identity(nInner, nInner)).norm() < tol);
	// The first moment is still the average, and the default has the monomial moments
	CHECK_THAT(VE.MomentFactor()(0, 0), Catch::Matchers::WithinAbs(1., tol));
	CHECK(ves::V2D(elongatedPolygon, k).MomentFactor().isIdentity(0.));
}

TEST_CASE("2D Inertial Basis") {
	SECTION("Same as the scaled monomials if the inertia is the same in every direction") {
		const ves::V2D scaled(regularPolygon(6), 3), VE(regularPolygon(6), 3, -1, inertial);
		CHECK((VE.BasisTransform() - scaled.BasisTransform()).norm() < 1e-12);
		CHECK((VE.PiGrad() - scaled.PiGrad()).norm() < 1e-9);
	}
	SECTION("Independent of the proportions of the element") {
		// Scaled monomials lose all digits here
		for (const double height : {1., .1, .001}) {
			const int k = 6, nk = mnl::PSpace2D::SpaceDim(k);
			const ves::V2D VE({{0., 0.}, {1., 0.}, {1., height}, {0., height}}, k, -1, inertial);
			const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nk, nk);
			CHECK((VE.PiGrad() * VE.D() - I).norm() < tol);
			CHECK((VE.Pi0() * VE.D() - I).norm() < tol);
		}
	}
}

struct TestPolyhedron {
	TestPolyhedron(const std::vector<Eigen::Vector3d>& points, const std::vector<std::vector<size_t>>& faceIndices, const int k,
	               const ves::ElementOptions& faceOptions, const ves::ElementOptions& options) {
		for (const auto& indices : faceIndices)
			faces.emplace_back(ptp::Polygon3D::GetVertices(points, indices), k, faceOptions);
		std::vector<ves::V3D_Face*> pointers;
		for (auto& face : faces)
			pointers.emplace_back(&face);
		VE = std::make_unique<ves::V3D>(pointers, k, std::vector<size_t>{}, -1, options);
	}
	std::vector<ves::V3D_Face> faces;
	std::unique_ptr<ves::V3D> VE;
};

const std::vector<std::vector<size_t>> hexahedronFaces{{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {0, 4, 7, 3}};
const std::vector<std::vector<size_t>> tetrahedronFaces{{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}};

TEST_CASE("3D Options Give the Same Projections") {
	// Sheared box, so that the basis has cross terms
	const std::vector<Eigen::Vector3d> vertices{{0., 0., 0.}, {2., .5, 0.}, {2.4, 1.5, .1}, {.4, 1., .1}, {.2, .1, .6}, {2.2, .6, .6}, {2.6, 1.6, .7}, {.6, 1.1, .7}};
	std::vector<Eigen::Vector3d> points;
	for (int i = 0; i < 64; ++i)
		points.emplace_back((i % 4) * .8, (i / 4 % 4) * .5, (i / 16) * .25);
	for (int k = 1; k <= 3; ++k) {
		const int nk = mnl::PSpace3D::SpaceDim(k), nInner = mnl::PSpace3D::SpaceDim(k - 2), nInnerFace = mnl::PSpace2D::SpaceDim(k - 2);
		const TestPolyhedron reference(vertices, hexahedronFaces, k, {}, {});
		const Eigen::MatrixXd P = MonomialValues(*reference.VE, points, nk);
		const int nDof = (int)reference.VE->PiGrad().cols();
		for (const auto& [faceName, faceOptions] : allOptions) {
			for (const auto& [name, options] : allOptions) {
				SECTION("Faces: " + faceName + ", polyhedron: " + name + ", k=" + std::to_string(k)) {
					const TestPolyhedron element(vertices, hexahedronFaces, k, faceOptions, options);
					const auto& VE = *element.VE;
					const Eigen::MatrixXd Q = MonomialValues(VE, points, nk);
					Eigen::MatrixXd T = Eigen::MatrixXd::Identity(nDof, nDof); // reference DOFs = T * DOFs
					T.bottomRightCorner(nInner, nInner) = ToReferenceMoments(*reference.VE, VE, points, nInner);
					for (int f = 0; f < 6 && nInnerFace > 0; ++f) {
						// Moments of polynomials up to order k - 2 >= 1 are enough to relate the DOFs of the faces, which are only used up to that order
						const int start = nDof - nInner - (6 - f) * nInnerFace;
						const Eigen::MatrixXd polynomials = MonomialValues(*reference.VE, points, nk).colPivHouseholderQr().solve(Q);
						const Eigen::MatrixXd DReference = reference.VE->D().middleRows(start, nInnerFace) * polynomials;
						const Eigen::MatrixXd DT = VE.D().middleRows(start, nInnerFace).transpose();
						T.block(start, start, nInnerFace, nInnerFace) = DT.colPivHouseholderQr().solve(DReference.transpose()).transpose();
					}
					CHECK((Q * VE.PiGrad() - P * reference.VE->PiGrad() * T).norm() < tol);
					CHECK((Q * VE.Pi0() - P * reference.VE->Pi0() * T).norm() < tol);
					CHECK((VE.PiGrad() * VE.D() - Eigen::MatrixXd::Identity(nk, nk)).norm() < tol);
					CHECK((VE.Pi0() * VE.D() - Eigen::MatrixXd::Identity(nk, nk)).norm() < tol);
				}
			}
		}
	}
}

TEST_CASE("3D Inertial Basis on Flat Elements") {
	// Scaled monomials lose all digits here, the error of Pi0 is about 50
	const double tol = 1e-4;
	const int k = 5, nk = mnl::PSpace3D::SpaceDim(k);
	const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(nk, nk);
	for (const auto& options : {inertial, inertialOrthonormal}) {
		const TestPolyhedron tetrahedron({{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., .1}}, tetrahedronFaces, k, options, options);
		CHECK((tetrahedron.VE->PiGrad() * tetrahedron.VE->D() - I).norm() < tol);
		CHECK((tetrahedron.VE->Pi0() * tetrahedron.VE->D() - I).norm() < tol);
	}
}

int main(int argc, char* argv[]) {
	int result = Catch::Session().run(argc, argv);
	return result;
}
