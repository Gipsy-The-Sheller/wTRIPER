#ifndef WTRIPER_SUBMODEL_HPP
#define WTRIPER_SUBMODEL_HPP

// =============================================================================
//  Spectral DNA substitution models: T92 and F84
//
//  Base order matches data.hpp: 0=A, 1=C, 2=G, 3=T.
//
//  Both models are reversible with only two distinct non-zero eigenvalues
//  (one simple + one double), so their 4x4 transition matrix has the closed
//  form
//      P_xy(t) = pi_y * ( 1 + sum_r exp(-lambda_r t) psi_r(x) psi_r(y) )
//  with three orthonormal eigenfunctions psi_1, psi_2, psi_3 in L^2(pi).
//
//  See manuscript/t92_derivation.md for the corresponding site-pattern
//  likelihood and MSC formulas.
// =============================================================================

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace wtriper {

using BaseFreq = std::array<double, 4>;                 // A,C,G,T
using PsiTable = std::array<std::array<double, 4>, 3>;  // psi_1,psi_2,psi_3

struct SpectralDNAModel {
	std::string name;              // "JC69"/"T92"/"F84" (diagnostic)
	BaseFreq pi{};
	std::array<double, 3> lambda{}; // decay rates: [0]=u, [1]=[2]=v
	PsiTable psi{};

	// Triple-moment constants for the fixed-history pattern formula.
	// E[psi_1 psi_2^2], E[psi_1 psi_3^2], E[psi_1^3], E[psi_2^3], E[psi_3^3].
	double triple1psi2 = 0.0;
	double triple1psi3 = 0.0;
	double m1 = 0.0;
	double m2 = 0.0;
	double m3 = 0.0;

	// Full third-moment tensor E[psi_r psi_s psi_t], r,s,t in {0,1,2}.
	// Needed for F81 (three equal eigenvalues and non-sparse mixed moments)
	// and for any model whose triple moments are not captured by the legacy
	// sparse constants above.
	double triple[3][3][3]{};

	// Transition probability P(x -> y in time t), t in expected substitutions.
	double transition(int x, int y, double t) const {
		double v = 1.0;
		for (int r = 0; r < 3; ++r) {
			v += std::exp(-lambda[r] * t) * psi[r][x] * psi[r][y];
		}
		return pi[y] * v;
	}

	// P(a,b,c) on a three-leaf star with branch lengths tA,tB,tC and
	// stationary central distribution pi; states a,b,c in {0,1,2,3}.
	// Strict-clock fixed history ((A,B),C) is the special case
	// tA=tB=tau1, tC=2*tau2-tau1.
	double fixedHistoryPatternProbability(int a, int b, int c,
	                                      double tA, double tB, double tC) const {
		const int st[3] = { a, b, c };
		const double t[3] = { tA, tB, tC };
		double q[3][3];
		for (int r = 0; r < 3; ++r)
			for (int i = 0; i < 3; ++i)
				q[r][i] = std::exp(-lambda[r] * t[i]);

		double val = 1.0;
		// Pair terms.
		for (int i = 0; i < 3; ++i)
			for (int j = i + 1; j < 3; ++j)
				for (int r = 0; r < 3; ++r)
					val += q[r][i] * q[r][j] * psi[r][st[i]] * psi[r][st[j]];

		// Full triple-moment terms.  For T92/F84 most of the 27 entries are
		// zero and reproduce the legacy sparse formula; for F81 (three equal
		// eigenvalues, arbitrary pi) all mixed entries are required.
		for (int r0 = 0; r0 < 3; ++r0)
			for (int r1 = 0; r1 < 3; ++r1)
				for (int r2 = 0; r2 < 3; ++r2) {
					double m = triple[r0][r1][r2];
					if (m == 0.0) continue;
					val += m * q[r0][0] * q[r1][1] * q[r2][2]
					       * psi[r0][a] * psi[r1][b] * psi[r2][c];
				}

		return pi[a] * pi[b] * pi[c] * val;
	}
};

inline void finalizeSpectralMoments(SpectralDNAModel& m);

// -----------------------------------------------------------------------------
//  T92: equal A/T and C/G frequencies, q_xy = pi_y for transversion and
//       K * pi_y for transition (A<->G or C<->T).
//       g = pi_C + pi_G (GC content), K = transition/transversion rate ratio.
// -----------------------------------------------------------------------------
inline SpectralDNAModel makeT92Model(double gc, double K) {
	if (!(gc > 0.0 && gc < 1.0))
		throw std::invalid_argument("T92: GC content must lie in (0,1)");
	if (!(K > 0.0) || !std::isfinite(K))
		throw std::invalid_argument("T92: transition/transversion ratio K must be > 0");
	const double a = 0.5 * (1.0 - gc);
	const double c = 0.5 * gc;
	const double h = gc * (1.0 - gc); // = 4ac
	const double denom = 1.0 + 2.0 * K * h;
	const double u = 2.0 / denom;
	const double v = (K + 1.0) / denom;

	SpectralDNAModel m;
	m.name = "T92";
	m.pi = { a, c, c, a }; // A,C,G,T
	m.lambda = { u, v, v };
	m.psi[0] = { 1.0, -1.0, 1.0, -1.0 };
	const double r2c = std::sqrt(2.0 * c / a);
	const double r2a = std::sqrt(2.0 * a / c);
	m.psi[1] = { r2c, 0.0, -r2a, 0.0 }; // A,G support
	m.psi[2] = { 0.0, r2a, 0.0, -r2c }; // C,T support
	m.triple1psi2 = 1.0;
	m.triple1psi3 = -1.0;
	m.m1 = 0.0;
	m.m2 = std::sqrt(2.0) * (2.0 * gc - 1.0) / std::sqrt(gc * (1.0 - gc));
	m.m3 = -m.m2;
	finalizeSpectralMoments(m);
	return m;
}

// -----------------------------------------------------------------------------
//  F84: arbitrary stationary frequencies pi, transition rates multiplied by
//       (1 + kappa/pi_R) inside purines and (1 + kappa/pi_Y) inside
//       pyrimidines.
// -----------------------------------------------------------------------------
inline SpectralDNAModel makeF84Model(BaseFreq const& pi, double kappa) {
	if (!(pi[0] > 0.0 && pi[1] > 0.0 && pi[2] > 0.0 && pi[3] > 0.0))
		throw std::invalid_argument("F84: all base frequencies must be > 0");
	const double pA = pi[0], pC = pi[1], pG = pi[2], pT = pi[3];
	const double pR = pA + pG;
	const double pY = pC + pT;
	const double fR = 1.0 + kappa / pR;
	const double fY = 1.0 + kappa / pY;
	if (!(fR > 0.0 && fY > 0.0))
		throw std::invalid_argument("F84: kappa makes a transition rate non-positive");
	const double r = 2.0 * pR * pY
	                 + 2.0 * pA * pG * fR
	                 + 2.0 * pC * pT * fY;
	if (!(r > 0.0))
		throw std::invalid_argument("F84: non-positive expected substitution rate");
	const double u = 1.0 / r;
	const double v = (kappa + 1.0) / r;

	SpectralDNAModel m;
	m.name = "F84";
	m.pi = { pA, pC, pG, pT };
	m.lambda = { u, v, v };

	const double llR = std::sqrt(pY / pR);   // +sqrt(piY/piR) on R
	const double llY = -std::sqrt(pR / pY);  // -sqrt(piR/piY) on Y
	m.psi[0] = { llR, llY, llR, llY };

	m.psi[1] = { std::sqrt(pG / (pR * pA)), 0.0,
	             -std::sqrt(pA / (pR * pG)), 0.0 };
	m.psi[2] = { 0.0, std::sqrt(pT / (pY * pC)),
	             0.0, -std::sqrt(pC / (pY * pT)) };

	m.triple1psi2 = llR;
	m.triple1psi3 = llY;
	m.m1 = (pY - pR) / std::sqrt(pR * pY);
	m.m2 = (pG - pA) / std::sqrt(pR * pA * pG);
	m.m3 = (pT - pC) / std::sqrt(pY * pC * pT);
	finalizeSpectralMoments(m);
	return m;
}

// -----------------------------------------------------------------------------
//  JC69: equal frequencies, equal rates (T92 with g = 1/2, K = 1).
// -----------------------------------------------------------------------------
inline SpectralDNAModel makeJC69Model() {
	SpectralDNAModel m = makeT92Model(0.5, 1.0);
	m.name = "JC69";
	return m;
}

// -----------------------------------------------------------------------------
//  K2P/K80: equal frequencies, transition/transversion ratio K
//  (T92 with g = 1/2).
// -----------------------------------------------------------------------------
inline SpectralDNAModel makeK2PModel(double K) {
	SpectralDNAModel m = makeT92Model(0.5, K);
	m.name = "K2P";
	return m;
}

// Compute the full triple-moment tensor E[psi_r psi_s psi_t] from pi and psi.
// The legacy sparse fields are filled from this tensor for compatibility.
inline void finalizeSpectralMoments(SpectralDNAModel& m) {
	for (int r = 0; r < 3; ++r)
		for (int s = 0; s < 3; ++s)
			for (int t = 0; t < 3; ++t)
				m.triple[r][s][t] = 0.0;
	for (int r = 0; r < 3; ++r)
		for (int s = 0; s < 3; ++s)
			for (int t = 0; t < 3; ++t)
				for (int x = 0; x < 4; ++x)
					m.triple[r][s][t] += m.pi[x] * m.psi[r][x] * m.psi[s][x] * m.psi[t][x];

	m.triple1psi2 = m.triple[0][1][1];
	m.triple1psi3 = m.triple[0][2][2];
	m.m1 = m.triple[0][0][0];
	m.m2 = m.triple[1][1][1];
	m.m3 = m.triple[2][2][2];
}

// -----------------------------------------------------------------------------
//  F81: arbitrary stationary frequencies, all substitution rates equal.
//  Q_raw = 1 pi^T - I; eigenvalues 0, -1 (triple); lambda = 1/(1 - sum pi^2).
// -----------------------------------------------------------------------------
inline SpectralDNAModel makeF81Model(BaseFreq const& piIn) {
	double sum = 0.0;
	for (double p : piIn) {
		if (!(p > 0.0)) throw std::invalid_argument("F81: all base frequencies must be > 0");
		sum += p;
	}
	if (!(sum > 0.0)) throw std::invalid_argument("F81: bad base frequencies");

	SpectralDNAModel m;
	m.name = "F81";
	double sumSq = 0.0;
	for (int x = 0; x < 4; ++x) {
		m.pi[x] = piIn[x] / sum;
		sumSq += m.pi[x] * m.pi[x];
	}
	const double lam = 1.0 / (1.0 - sumSq);
	m.lambda = { lam, lam, lam };

	// Deterministic orthonormal basis of pi^perp via weighted Gram-Schmidt
	// on g_k(x) = 1{x=k} - pi_k, k = 0,1,2.
	std::array<std::array<double, 4>, 3> basis{};
	for (int k = 0; k < 3; ++k)
		for (int x = 0; x < 4; ++x)
			basis[k][x] = (x == k ? 1.0 : 0.0) - m.pi[k];

	for (int k = 0; k < 3; ++k) {
		for (int j = 0; j < k; ++j) {
			double dot = 0.0;
			for (int x = 0; x < 4; ++x)
				dot += m.pi[x] * basis[k][x] * basis[j][x];
			for (int x = 0; x < 4; ++x)
				basis[k][x] -= dot * basis[j][x];
		}
		double norm = 0.0;
		for (int x = 0; x < 4; ++x)
			norm += m.pi[x] * basis[k][x] * basis[k][x];
		norm = std::sqrt(std::max(norm, 0.0));
		if (norm <= 0.0) throw std::invalid_argument("F81: degenerate base frequencies");
		for (int x = 0; x < 4; ++x) {
			m.psi[k][x] = basis[k][x] / norm;
		}
	}
	finalizeSpectralMoments(m);
	return m;
}

} // namespace wtriper

#endif // WTRIPER_SUBMODEL_HPP
