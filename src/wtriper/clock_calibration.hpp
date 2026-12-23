#ifndef WTRIPER_CLOCK_CALIBRATION_HPP
#define WTRIPER_CLOCK_CALIBRATION_HPP

// =============================================================================
//  Star-limb clock calibration and signed rooted-triplet votes.
//
//  For a three-taxon star with limbs d=(d1,d2,d3), pairwise distances are
//      d12=d1+d2, d13=d1+d3, d23=d2+d3,
//  so the NJ / three-point inverse is
//      d1=(d12+d13-d23)/2, d2=(d12+d23-d13)/2, d3=(d13+d23-d12)/2.
//  Strict clock for a sister pair (i,j) means di=dj=tau1; the clock projection
//  keeping tau1 and tau2=(d_out+tau1)/2 fixed is
//      T_{ij}: di=dj=(di+dj)/2,  d_out unchanged,
//  which on pairwise distances is  rij unchanged, ri,out=rj,out=(di,out+dj,out)/2.
//
//  Pattern classes (base order T1,T2,T3):
//      0 = AAB: T1=T2 != T3        (supports 12|3)
//      1 = ABA: T1=T3 != T2        (supports 13|2)
//      2 = ABB: T2=T3 != T1        (supports 23|1)
//
//  The analytic map F(d)=(p_AAB,p_ABA,p_ABB) is computed from the model's
//  spectral fixed-history formula.  Clock calibration is exact F(Td); its
//  first-order induced kernel on pattern-class vectors is the rank-2 projection
//      K0 = [[1,0,0],[0,1/2,1/2],[0,1/2,1/2]]
//  around the sister pair 12, and cyclic permutations for other sister pairs.
//
//  For small sister asymmetry Delta=d_i-d_j, p_AAB loses a quadratic term:
//      p_AAB(Delta) = p_AAB(0) - b*Delta^2 + O(Delta^4),
//      D = p_ABB - p_ABA = dD*Delta + O(Delta^3),
//  so a calibrated AAB frequency can be restored by +lambda*D^2 with
//      lambda = b / dD^2.
//  As signed vote weights on the two discordant classes this is
//      w_ABB = +lambda*D,  w_ABA = -lambda*D
//  (one positive and one negative vote for AAB; signs flip with D).
//
//  The first-order projection preserves the argmax of a class vector whenever
//  the winner was already AAB > max(ABA,ABB), and increases its margin from
//  p_AAB-max(p_ABA,p_ABB) to p_AAB-(p_ABA+p_ABB)/2.
//
//  See manuscript/clock_calibration_votes.md for the analytic proof and the
//  same-base positivity identity
//      p_AAB - p_ABA = P(X1=X2) - P(X1=X3)
//                    = sum_r M_r (exp(-lambda_r d12) - exp(-lambda_r d13)).
// =============================================================================

#include "submodel.hpp"
#include "model_votes.hpp"
#include "triplets.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace wtriper {

using ClassVector = std::array<double, 3>;
using LimbVector = std::array<double, 3>;

// Pair index convention used everywhere in this header:
//   0 -> (0,1), class AAB
//   1 -> (0,2), class ABA
//   2 -> (1,2), class ABB
inline constexpr int CLOCK_PAIR_TABLE[3][2] = { { 0, 1 }, { 0, 2 }, { 1, 2 } };

inline LimbVector pairDistancesFromLimbs(LimbVector const& d) {
	return { d[0] + d[1], d[0] + d[2], d[1] + d[2] };
}

// NJ / three-point inverse: pairwise distances -> unrooted star limbs.
inline LimbVector starLimbsFromPairDistances(LimbVector const& pd) {
	return {
		0.5 * (pd[0] + pd[1] - pd[2]),
		0.5 * (pd[0] + pd[2] - pd[1]),
		0.5 * (pd[1] + pd[2] - pd[0])
	};
}

// Project star limbs onto the clock subspace for sisterPair (0=12,1=13,2=23),
// keeping the mean sister limb and the outgroup limb fixed.
inline LimbVector projectLimbsToClock(LimbVector const& d, int sisterPair) {
	if (sisterPair < 0 || sisterPair > 2)
		throw std::invalid_argument("sisterPair must be 0, 1 or 2");
	LimbVector r = d;
	const int i = CLOCK_PAIR_TABLE[sisterPair][0];
	const int j = CLOCK_PAIR_TABLE[sisterPair][1];
	const double avg = 0.5 * (r[(size_t)i] + r[(size_t)j]);
	r[(size_t)i] = avg;
	r[(size_t)j] = avg;
	return r;
}

// First-order clock projection K0 on a 3-vector whose component k belongs to
// the topology with sister pair k: keep the sister-pair component and average
// the two discordant components.
inline ClassVector firstOrderClockProject(ClassVector const& p, int sisterPair) {
	if (sisterPair < 0 || sisterPair > 2)
		throw std::invalid_argument("sisterPair must be 0, 1 or 2");
	ClassVector out = p;
	const int j = (sisterPair + 1) % 3;
	const int l = (sisterPair + 2) % 3;
	const double avg = 0.5 * (p[(size_t)j] + p[(size_t)l]);
	out[(size_t)j] = avg;
	out[(size_t)l] = avg;
	return out;
}

inline ClassVector firstOrderClockProject(ClassVector const& p) {
	// Pick the current winning class as the sister pair to preserve.
	int k = 0;
	if (p[1] > p[(size_t)k]) k = 1;
	if (p[2] > p[(size_t)k]) k = 2;
	return firstOrderClockProject(p, k);
}

// Sum over concrete nucleotide states for the three two-state pattern classes.
// State/position order is (T1,T2,T3); limb order is (t1,t2,t3).
inline ClassVector patternClassProbabilities(SpectralDNAModel const& model,
                                             double t1, double t2, double t3) {
	ClassVector out{ 0.0, 0.0, 0.0 };
	for (int a = 0; a < 4; ++a) {
		for (int b = 0; b < 4; ++b) {
			if (a == b) continue;
			out[0] += model.fixedHistoryPatternProbability(a, a, b, t1, t2, t3);
			out[1] += model.fixedHistoryPatternProbability(a, b, a, t1, t2, t3);
			out[2] += model.fixedHistoryPatternProbability(a, b, b, t1, t2, t3);
		}
	}
	return out;
}

inline ClassVector calibratedPatternClassProbabilities(
		SpectralDNAModel const& model, LimbVector const& limbs, int sisterPair) {
	const LimbVector r = projectLimbsToClock(limbs, sisterPair);
	return patternClassProbabilities(model, r[0], r[1], r[2]);
}

// ---------------------------------------------------------------------------
//  Analytic Delta-derivatives at the symmetric sister point.
//  Local coordinates: leaves 0 and 1 are sisters with branch lengths
//  t0=u+Delta/2, t1=u-Delta/2; leaf 2 has length outLimb.
//  The output value/d1/d2 are the 0th, 1st and 2nd Delta-derivatives.
// ---------------------------------------------------------------------------
struct PatternJet {
	double value = 0.0;
	double d1 = 0.0;
	double d2 = 0.0;
};

inline PatternJet addJet(PatternJet a, PatternJet const& b) {
	a.value += b.value;
	a.d1 += b.d1;
	a.d2 += b.d2;
	return a;
}

inline PatternJet patternProbabilityJet(SpectralDNAModel const& model,
                                        int a, int b, int c,
                                        double u, double outLimb) {
	const int st[3] = { a, b, c };
	double q[3][3];
	for (int r = 0; r < 3; ++r) {
		q[r][0] = std::exp(-model.lambda[(size_t)r] * u);
		q[r][1] = q[r][0];
		q[r][2] = std::exp(-model.lambda[(size_t)r] * outLimb);
	}

	double val = 1.0, first = 0.0, second = 0.0;
	// Pair terms.
	for (int i = 0; i < 3; ++i) {
		for (int j = i + 1; j < 3; ++j) {
			for (int r = 0; r < 3; ++r) {
				const double term = q[r][i] * q[r][j]
				                  * model.psi[(size_t)r][(size_t)st[i]]
				                  * model.psi[(size_t)r][(size_t)st[j]];
				const double mu0 = (i == 0 || j == 0) ? model.lambda[(size_t)r] : 0.0;
				const double mu1 = (i == 1 || j == 1) ? model.lambda[(size_t)r] : 0.0;
				const double slope = 0.5 * (mu1 - mu0);
				val += term;
				first += slope * term;
				second += slope * slope * term;
			}
		}
	}
	// Full triple-moment terms.
	for (int r0 = 0; r0 < 3; ++r0) {
		for (int r1 = 0; r1 < 3; ++r1) {
			for (int r2 = 0; r2 < 3; ++r2) {
				const double m = model.triple[r0][r1][r2];
				if (m == 0.0) continue;
				const double term = m * q[r0][0] * q[r1][1] * q[r2][2]
				                  * model.psi[(size_t)r0][(size_t)st[0]]
				                  * model.psi[(size_t)r1][(size_t)st[1]]
				                  * model.psi[(size_t)r2][(size_t)st[2]];
				const double slope = 0.5 * (model.lambda[(size_t)r1]
				                            - model.lambda[(size_t)r0]);
				val += term;
				first += slope * term;
				second += slope * slope * term;
			}
		}
	}
	const double pref = model.pi[(size_t)a] * model.pi[(size_t)b] * model.pi[(size_t)c];
	return { pref * val, pref * first, pref * second };
}

inline std::array<PatternJet, 3> classProbabilityJets(
		SpectralDNAModel const& model, double u, double outLimb) {
	std::array<PatternJet, 3> jets{};
	for (int a = 0; a < 4; ++a) {
		for (int b = 0; b < 4; ++b) {
			if (a == b) continue;
			jets[0] = addJet(jets[0], patternProbabilityJet(model, a, a, b, u, outLimb));
			jets[1] = addJet(jets[1], patternProbabilityJet(model, a, b, a, u, outLimb));
			jets[2] = addJet(jets[2], patternProbabilityJet(model, a, b, b, u, outLimb));
		}
	}
	return jets;
}

struct QuadraticClockCoefficients {
	double b = 0.0;          // -0.5 * p_AAB''(0) wrt Delta
	double dDdDelta = 0.0;   // d(p_ABB-p_ABA)/dDelta at 0
	double lambda = 0.0;     // b / dDdDelta^2
	bool valid = false;
};

// Local branch-length scale u (mean of the two sister limbs) and outgroup limb.
inline QuadraticClockCoefficients clockQuadraticCoefficients(
		SpectralDNAModel const& model, double u, double outLimb) {
	const auto jets = classProbabilityJets(model, u, outLimb);
	QuadraticClockCoefficients c;
	c.b = -0.5 * jets[0].d2;
	c.dDdDelta = jets[2].d1 - jets[1].d1;
	if (std::isfinite(c.b) && std::isfinite(c.dDdDelta)
	    && std::abs(c.dDdDelta) > 1e-15) {
		c.lambda = c.b / (c.dDdDelta * c.dDdDelta);
		c.valid = std::isfinite(c.lambda);
	}
	return c;
}

// D = p_ABB - p_ABA in the local coordinates where leaves 0,1 are sisters.
// Returns the signed vote weights on the two discordant classes for AAB:
//   w_ABB = +lambda*D, w_ABA = -lambda*D, net correction = +lambda*D^2.
struct SignedClockWeights {
	double D = 0.0;
	double lambda = 0.0;
	double correction = 0.0;
	double w_plus = 0.0;   // weight on the larger discordant class
	double w_minus = 0.0;  // weight on the smaller discordant class
};

inline SignedClockWeights makeSignedClockWeights(double lambda, double D) {
	SignedClockWeights w;
	w.D = D;
	w.lambda = lambda;
	w.correction = lambda * D * D;
	w.w_plus = lambda * D;
	w.w_minus = -lambda * D;
	return w;
}

// ---------------------------------------------------------------------------
//  Applying the first-order clock projection to a pre-counted triplet table.
//  For each triple the current winner component is kept and the two discordant
//  components are replaced by their average.  Works for both raw class counts
//  and zero-sum centered model votes.
// ---------------------------------------------------------------------------
inline void applyFirstOrderClockCalibration(PrecountedTriplets& pt) {
	const size_t n = pt.nTaxa;
	for (size_t a = 0; a < n; ++a) {
		for (size_t b = a + 1; b < n; ++b) {
			for (size_t c = b + 1; c < n; ++c) {
				auto& v = pt.canonical(a, b, c);
				int k = 0;
				if (v[1] > v[0]) k = 1;
				if (v[2] > v[(size_t)k]) k = 2;
				const int j = (k + 1) % 3;
				const int l = (k + 2) % 3;
				const double avg = 0.5 * (v[(size_t)j] + v[(size_t)l]);
				v[(size_t)j] = avg;
				v[(size_t)l] = avg;
			}
		}
	}
}

// ---------------------------------------------------------------------------
//  Raw pattern-class centered votes from pairwise joint counts, O(n^2 L + n^3).
//
//  For pair (i,j), S_ij = sum_a joint_ij(a,a) is the count of sites where
//  Xi=Xj.  Because p_AAB = S_12 - N_AAA (and cyclic), the centered class votes
//  p_i - (p_j+p_l)/2 equal
//      q_12 = S_12 - (S_13+S_23)/2,  etc.,
//  so N_AAA cancels and no three-way scan is needed.
// ---------------------------------------------------------------------------
inline std::vector<double> pairSameBaseCounts(PairJointCounts const& pjc) {
	const size_t n = pjc.nTaxa;
	std::vector<double> same(n * n, 0.0);
	for (size_t a = 0; a < n; ++a) {
		for (size_t b = a + 1; b < n; ++b) {
			auto const& cnt = pjc.joint[a * n + b];
			double s = 0.0;
			for (int x = 0; x < 4; ++x) s += cnt[(size_t)((x << 2) | x)];
			same[a * n + b] = s;
			same[b * n + a] = s;
		}
	}
	return same;
}

inline PrecountedTriplets buildPairwiseClassPrecountedTriplets(
		PairJointCounts const& pjc, bool normalize = true) {
	const size_t n = pjc.nTaxa;
	PrecountedTriplets pt;
	pt.nTaxa = n;
	pt.votes.assign(n * n * n, std::array<double, 3>{ 0.0, 0.0, 0.0 });
	pt.voteSquares.assign(n * n * n, std::array<double, 3>{ 0.0, 0.0, 0.0 });
	if (n < 3) return pt;

	const auto same = pairSameBaseCounts(pjc);
	const double denom = (normalize && pjc.nSites > 0)
		? (double)pjc.nSites : 1.0;

	for (size_t a = 0; a < n; ++a) {
		for (size_t b = a + 1; b < n; ++b) {
			const double sab = same[a * n + b] / denom;
			for (size_t c = b + 1; c < n; ++c) {
				const double sac = same[a * n + c] / denom;
				const double sbc = same[b * n + c] / denom;
				pt.canonical(a, b, c) = {
					sab - 0.5 * (sac + sbc),
					sac - 0.5 * (sab + sbc),
					sbc - 0.5 * (sab + sac)
				};
			}
		}
	}
	return pt;
}

// ---------------------------------------------------------------------------
//  Pairwise model-corrected distances from the joint base counts.
//  For mode r: E[psi_r(X_i)psi_r(X_j)] = exp(-lambda_r d_ij), estimated by
//  (1/total) * sum_ab J_ab psi_r(a)psi_r(b).  Multiple modes are averaged.
// ---------------------------------------------------------------------------
inline std::vector<double> estimatePairDistancesFromJointCounts(
		PairJointCounts const& pjc, SpectralDNAModel const& model) {
	const size_t n = pjc.nTaxa;
	const double nan = std::numeric_limits<double>::quiet_NaN();
	std::vector<double> dist(n * n, nan);
	for (size_t a = 0; a < n; ++a) {
		for (size_t b = a + 1; b < n; ++b) {
			auto const& cnt = pjc.joint[a * n + b];
			double total = 0.0;
			for (int idx = 0; idx < 16; ++idx) total += cnt[(size_t)idx];
			if (!(total > 0.0)) continue;

			double sum = 0.0;
			int count = 0;
			for (int r = 0; r < 3; ++r) {
				if (!(model.lambda[(size_t)r] > 0.0)) continue;
				double m = 0.0;
				for (int x = 0; x < 4; ++x)
					for (int y = 0; y < 4; ++y)
						m += cnt[(size_t)((x << 2) | y)]
						   * model.psi[(size_t)r][(size_t)x]
						   * model.psi[(size_t)r][(size_t)y];
				const double ratio = m / total;
				if (!(ratio > 1e-12) || !std::isfinite(ratio)) continue;
				double d = (ratio >= 1.0)
					? 0.0
					: -std::log(ratio) / model.lambda[(size_t)r];
				if (d >= 0.0 && std::isfinite(d)) {
					sum += d;
					++count;
				}
			}
			if (count > 0) {
				const double d = sum / (double)count;
				dist[a * n + b] = d;
				dist[b * n + a] = d;
			}
		}
	}
	return dist;
}

// Apply the full second-order clock calibration to each triple: first-order
// K0 projection (average the two discordant components) plus the signed
// correction +lambda*D^2 on the winner.  Uses local star limbs estimated from
// pairwise model-corrected distances.  pt is assumed to be built from raw
// normalized class votes (buildPairwiseClassPrecountedTriplets(..., true)).
inline void applyQuadraticClockCalibration(PrecountedTriplets& pt,
                                           PairJointCounts const& pjc,
                                           SpectralDNAModel const& model) {
	if (pt.nTaxa != pjc.nTaxa)
		throw std::invalid_argument("quadratic clock calibration: taxon count mismatch");
	const size_t n = pjc.nTaxa;
	const auto same = pairSameBaseCounts(pjc);
	const auto dist = estimatePairDistancesFromJointCounts(pjc, model);
	const double denom = (pjc.nSites > 0) ? (double)pjc.nSites : 1.0;

	for (size_t a = 0; a < n; ++a) {
		for (size_t b = a + 1; b < n; ++b) {
			for (size_t c = b + 1; c < n; ++c) {
				const double dab = dist[a * n + b];
				const double dac = dist[a * n + c];
				const double dbc = dist[b * n + c];
				if (!(std::isfinite(dab) && std::isfinite(dac) && std::isfinite(dbc)))
					continue;
				const LimbVector limbs = starLimbsFromPairDistances({ dab, dac, dbc });
				if (!(limbs[0] > 0.0 && limbs[1] > 0.0 && limbs[2] > 0.0))
					continue;

				auto& v = pt.canonical(a, b, c);
				int k = 0;
				if (v[1] > v[0]) k = 1;
				if (v[2] > v[(size_t)k]) k = 2;

				// Local ordering: i,j are the winning sister pair; out is
				// the remaining taxon.  Local class 1 is (i,out), local class 2
				// is (j,out), so D = p_local_ABB - p_local_ABA = S(j,out)-S(i,out).
				size_t i = 0, j = 0, out = 0;
				double limbI = 0.0, limbJ = 0.0, limbOut = 0.0;
				double sIout = 0.0, sJout = 0.0;
				if (k == 0) {
					i = a; j = b; out = c;
					limbI = limbs[0]; limbJ = limbs[1]; limbOut = limbs[2];
					sIout = same[a * n + c]; sJout = same[b * n + c];
				}
				else if (k == 1) {
					i = a; j = c; out = b;
					limbI = limbs[0]; limbJ = limbs[2]; limbOut = limbs[1];
					sIout = same[a * n + b]; sJout = same[c * n + b];
				}
				else {
					i = b; j = c; out = a;
					limbI = limbs[1]; limbJ = limbs[2]; limbOut = limbs[0];
					sIout = same[b * n + a]; sJout = same[c * n + a];
				}
				(void)i; (void)j; (void)out;

				const double D = (sJout - sIout) / denom;
				const double u = 0.5 * (limbI + limbJ);
				const auto coef = clockQuadraticCoefficients(model, u, limbOut);
				if (!coef.valid) continue;
				const double delta = coef.lambda * D * D;
				if (!std::isfinite(delta)) continue;

				// Full second-order calibration = first-order K0 projection
				// (average the two discordant components) plus the signed
				// quadratic correction lambda*D^2.
				const int jj = (k + 1) % 3;
				const int ll = (k + 2) % 3;
				const double avg = 0.5 * (v[(size_t)jj] + v[(size_t)ll]);
				v[(size_t)jj] = avg;
				v[(size_t)ll] = avg;
				// Adding delta to the winner class probability while preserving
				// zero sum in centered votes: +delta on winner, -delta/2 on losers.
				v[(size_t)k] += delta;
				v[(size_t)jj] -= 0.5 * delta;
				v[(size_t)ll] -= 0.5 * delta;
			}
		}
	}
}

} // namespace wtriper

#endif // WTRIPER_CLOCK_CALIBRATION_HPP
