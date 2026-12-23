#ifndef WTRIPER_MODEL_VOTES_HPP
#define WTRIPER_MODEL_VOTES_HPP

// =============================================================================
//  Model-aware rooted-triplet votes (JC69 / F81 / K2P / T92 / F84)
//
//  For a reversible model with orthonormal eigenfunctions psi_r and rates
//  lambda_r, the pairwise mode correlation is
//      sum_sites psi_r(x_a) psi_r(x_b).
//  A centered rooted-triplet vote for AB|C is
//      V_r^{AB|C} = F_r(a,b) - 0.5 * (F_r(a,c) + F_r(b,c)),
//  whose expectation is strictly positive for the true rooted topology under
//  the strict clock / MSC.  Votes are linear in the pairwise joint base-count
//  matrices, so the expensive alignment scan is only O(n^2 L) (not O(n^3 L)).
//
//  The pairwise joint counts are model-independent and can be cached to disk.
// =============================================================================

#include "data.hpp"
#include "submodel.hpp"
#include "triplets.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>

namespace wtriper {

using SignedBaseMatrix = vector<signed char>;

struct PairJointCounts {
	size_t nTaxa = 0;
	index_t nSites = 0;
	vector<array<double, 16> > joint; // canonical a<b stored at a*nTaxa+b
	vector<string> taxonNames;        // id -> name (for Newick output after cache load)
	BaseFreq baseFreq{};
	double tsCount = 0.0;
	double tvCount = 0.0;

	double tsTvRatio() const noexcept {
		return (tvCount > 0.0) ? tsCount / tvCount : 0.0;
	}
};

// Build majority-base matrix (nTaxa x nSites, row-major) and empirical base
// frequencies from alignment counts.
template<class DataClass>
SignedBaseMatrix buildMajorityBaseMatrix(DataClass const& data,
                                         size_t nTaxa,
                                         index_t nSites,
                                         BaseFreq& baseFreq) {
	SignedBaseMatrix base((size_t)nTaxa * (size_t)nSites, (signed char)-1);
	BaseFreq total = { 0.0, 0.0, 0.0, 0.0 };

	for (auto const& e : data.elements) {
#ifdef _OPENMP
#pragma omp parallel
#endif
		{
			BaseFreq local = { 0.0, 0.0, 0.0, 0.0 };
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
			for (size_t t = 0; t < nTaxa; ++t) {
				if (!e.hasTaxon(t)) continue;
				auto const& row = e.cnts[(size_t)e.taxon2row[t]];
				signed char* dst = base.data()
					+ t * (size_t)nSites + (size_t)e.iGenomePosBegin;
				for (index_t j = 0; j < e.nPos; ++j) {
					int b = majorityBaseFromCounts(row[(size_t)j]);
					dst[j] = (signed char)b;
					if (b >= 0) local[(size_t)b] += 1.0;
				}
			}
#ifdef _OPENMP
#pragma omp critical
#endif
			for (int b = 0; b < 4; ++b) total[b] += local[b];
		}
	}

	double sum = total[0] + total[1] + total[2] + total[3];
	if (sum > 0.0) {
		for (int b = 0; b < 4; ++b) baseFreq[b] = total[b] / sum;
	}
	else {
		baseFreq = { 0.25, 0.25, 0.25, 0.25 };
	}
	return base;
}

// Build pairwise 4x4 joint base-count matrices for all canonical taxon pairs
// (a < b), with optional per-site weights.  Cost O(n^2 L).
inline PairJointCounts buildPairJointCounts(SignedBaseMatrix const& base,
                                            size_t nTaxa,
                                            index_t nSites,
                                            vector<double> const& siteWeights) {
	PairJointCounts pjc;
	pjc.nTaxa = nTaxa;
	pjc.nSites = nSites;
	pjc.joint.assign(nTaxa * nTaxa, array<double, 16>{});
	const bool uniformW = siteWeights.empty();
	const double* sw = uniformW ? nullptr : siteWeights.data();

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (size_t a = 0; a < nTaxa; ++a) {
		signed char const* pa = base.data() + a * (size_t)nSites;
		for (size_t b = a + 1; b < nTaxa; ++b) {
			signed char const* pb = base.data() + b * (size_t)nSites;
			array<double, 16> cnt{};
			if (uniformW) {
				for (index_t j = 0; j < nSites; ++j) {
					int xa = pa[j], xb = pb[j];
					if (xa < 0 || xb < 0) continue;
					cnt[(size_t)((xa << 2) | xb)] += 1.0;
				}
			}
			else {
				for (index_t j = 0; j < nSites; ++j) {
					int xa = pa[j], xb = pb[j];
					if (xa < 0 || xb < 0) continue;
					cnt[(size_t)((xa << 2) | xb)] += sw[(size_t)j];
				}
			}
			pjc.joint[a * nTaxa + b] = cnt;
		}
	}

	// Aggregate transition / transversion pair counts across all pairs.
	double ts = 0.0, tv = 0.0;
	for (size_t a = 0; a < nTaxa; ++a) {
		for (size_t b = a + 1; b < nTaxa; ++b) {
			auto const& c = pjc.joint[a * nTaxa + b];
			for (int x = 0; x < 4; ++x) {
				for (int y = 0; y < 4; ++y) {
					if (x == y) continue;
					double val = c[(size_t)((x << 2) | y)];
					if (val == 0.0) continue;
					bool trans = (x == 0 && y == 2) || (x == 2 && y == 0)
					             || (x == 1 && y == 3) || (x == 3 && y == 1);
					if (trans) ts += val; else tv += val;
				}
			}
		}
	}
	pjc.tsCount = ts;
	pjc.tvCount = tv;
	return pjc;
}

// ---------------------------------------------------------------------------
//  Optional binary cache for the pairwise joint counts (model independent).
// ---------------------------------------------------------------------------
inline void savePairJointCache(std::string const& path,
                               PairJointCounts const& pjc) {
	std::ofstream out(path, std::ios::binary);
	if (!out) throw std::runtime_error("cannot write joint cache: " + path);
	const char magic[8] = { 'W', 'T', 'P', 'J', 'O', 'I', 'N', 'T' };
	out.write(magic, 8);
	uint64_t n = (uint64_t)pjc.nTaxa;
	int64_t L = (int64_t)pjc.nSites;
	out.write(reinterpret_cast<char const*>(&n), sizeof(n));
	out.write(reinterpret_cast<char const*>(&L), sizeof(L));
	out.write(reinterpret_cast<char const*>(pjc.baseFreq.data()),
	          sizeof(double) * 4);
	out.write(reinterpret_cast<char const*>(&pjc.tsCount), sizeof(double));
	out.write(reinterpret_cast<char const*>(&pjc.tvCount), sizeof(double));
	for (uint64_t i = 0; i < n; ++i) {
		uint64_t len = (i < pjc.taxonNames.size())
			? (uint64_t)pjc.taxonNames[(size_t)i].size() : 0;
		out.write(reinterpret_cast<char const*>(&len), sizeof(len));
		if (len) out.write(pjc.taxonNames[(size_t)i].data(), (std::streamsize)len);
	}
	size_t count = pjc.joint.size();
	out.write(reinterpret_cast<char const*>(pjc.joint.data()),
	          sizeof(array<double, 16>) * count);
	if (!out) throw std::runtime_error("error writing joint cache: " + path);
}

inline bool loadPairJointCache(std::string const& path,
                               PairJointCounts& pjc) {
	std::ifstream in(path, std::ios::binary);
	if (!in) return false;
	char magic[8];
	in.read(magic, 8);
	if (!in || std::memcmp(magic, "WTPJOINT", 8) != 0) return false;
	uint64_t n = 0;
	int64_t L = 0;
	in.read(reinterpret_cast<char*>(&n), sizeof(n));
	in.read(reinterpret_cast<char*>(&L), sizeof(L));
	in.read(reinterpret_cast<char*>(pjc.baseFreq.data()), sizeof(double) * 4);
	in.read(reinterpret_cast<char*>(&pjc.tsCount), sizeof(double));
	in.read(reinterpret_cast<char*>(&pjc.tvCount), sizeof(double));
	if (!in) return false;
	pjc.nTaxa = (size_t)n;
	pjc.nSites = (index_t)L;
	pjc.taxonNames.assign(pjc.nTaxa, string());
	for (size_t i = 0; i < pjc.nTaxa; ++i) {
		uint64_t len = 0;
		in.read(reinterpret_cast<char*>(&len), sizeof(len));
		if (!in) return false;
		pjc.taxonNames[i].resize((size_t)len);
		if (len) in.read(pjc.taxonNames[i].data(), (std::streamsize)len);
		if (!in) return false;
		common::taxonName2ID[pjc.taxonNames[i]];
	}
	pjc.joint.resize(pjc.nTaxa * pjc.nTaxa);
	in.read(reinterpret_cast<char*>(pjc.joint.data()),
	        sizeof(array<double, 16>) * pjc.joint.size());
	if (!in) return false;
	return true;
}

// ---------------------------------------------------------------------------
//  Model construction from alignment summary statistics.
// ---------------------------------------------------------------------------
struct FittedModel {
	SpectralDNAModel model;
	std::string name;
	double rateParam = 0.0; // K for K2P/T92, kappa for F84
	double gc = 0.0;
	double tsTv = 0.0;
};

inline std::string upperModelName(std::string s) {
	for (char& c : s) {
		if (c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');
	}
	return s;
}

inline FittedModel fitRequestedModel(std::string modelName,
                                     BaseFreq const& freqIn,
                                     double tsTv) {
	BaseFreq f = freqIn;
	double s = f[0] + f[1] + f[2] + f[3];
	if (!(s > 0.0)) f = { 0.25, 0.25, 0.25, 0.25 };
	else for (double& x : f) x /= s;

	std::string name = upperModelName(modelName);
	FittedModel fm;
	fm.tsTv = tsTv;

	if (name == "JC" || name == "JC69") {
		fm.name = "JC69";
		fm.model = makeJC69Model();
	}
	else if (name == "F81") {
		fm.name = "F81";
		fm.model = makeF81Model(f);
	}
	else if (name == "K2P" || name == "K80") {
		double K = 2.0 * tsTv;
		if (!(K > 1e-4) || !std::isfinite(K)) K = 1.0;
		fm.name = "K2P";
		fm.rateParam = K;
		fm.model = makeK2PModel(K);
	}
	else if (name == "T92") {
		// Constrain pi_A = pi_T = a, pi_C = pi_G = c (a + c = 1/2).
		double a = 0.5 * (f[0] + f[3]);
		double c = 0.5 * (f[1] + f[2]);
		double g = 2.0 * c;
		double h = g * (1.0 - g);
		double K = (h > 0.0) ? tsTv / (2.0 * h) : 1.0;
		if (!(K > 1e-4) || !std::isfinite(K)) K = 1.0;
		fm.name = "T92";
		fm.gc = g;
		fm.rateParam = K;
		fm.model = makeT92Model(g, K);
	}
	else if (name == "F84") {
		double pR = f[0] + f[2];
		double pY = f[1] + f[3];
		double transMass = 2.0 * pR * pY;
		double baseTrans = 2.0 * f[0] * f[2] + 2.0 * f[1] * f[3];
		double slope = 2.0 * f[0] * f[2] / pR + 2.0 * f[1] * f[3] / pY;
		double kappa = (slope > 0.0 ? (tsTv * transMass - baseTrans) / slope : 0.0);
		if (!(kappa > 0.0) || !std::isfinite(kappa)) kappa = 0.0;
		fm.name = "F84";
		fm.rateParam = kappa;
		fm.model = makeF84Model(f, kappa);
	}
	else {
		throw std::invalid_argument(
			"unknown model '" + modelName +
			"' (choose JC, F81, K2P, T92 or F84)");
	}
	return fm;
}

// ---------------------------------------------------------------------------
//  Mode weights and model-aware pre-counted triplet votes.
// ---------------------------------------------------------------------------
inline std::array<double, 3> modeWeightsEqual() {
	return { 1.0, 1.0, 1.0 };
}

// lambda-weighted (small-branch matched filter) mode weights.
inline std::array<double, 3> modeWeightsEigen(SpectralDNAModel const& m) {
	std::array<double, 3> w = { m.lambda[0], m.lambda[1], m.lambda[2] };
	double s = w[0] + w[1] + w[2];
	if (s > 0.0) for (double& x : w) x /= s;
	return w;
}

// inverse-eigenvalue mode weights.
inline std::array<double, 3> modeWeightsInvEigen(SpectralDNAModel const& m) {
	std::array<double, 3> w = {
		m.lambda[0] > 0.0 ? 1.0 / m.lambda[0] : 0.0,
		m.lambda[1] > 0.0 ? 1.0 / m.lambda[1] : 0.0,
		m.lambda[2] > 0.0 ? 1.0 / m.lambda[2] : 0.0
	};
	double s = w[0] + w[1] + w[2];
	if (s > 0.0) for (double& x : w) x /= s;
	return w;
}

// M_r = sum_a pi_a^2 psi_r(a)^2 (same-base margin coefficients).
inline std::array<double, 3> modeWeightsM(SpectralDNAModel const& m) {
	std::array<double, 3> w{};
	for (int r = 0; r < 3; ++r)
		for (int x = 0; x < 4; ++x) {
			double p = m.pi[x] * m.psi[r][x];
			w[r] += p * p;
		}
	double s = w[0] + w[1] + w[2];
	if (s > 0.0) for (double& x : w) x /= s;
	return w;
}

inline std::array<double, 3> computeModeWeights(
		SpectralDNAModel const& m, std::string const& scheme,
		bool hasUser, std::array<double, 3> const& userW) {
	std::array<double, 3> w;
	std::string sc = scheme.empty() ? std::string("eigen") : scheme;
	for (char& c : sc) if (c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');
	if (hasUser) {
		w = userW;
	}
	else if (sc == "EQUAL") w = modeWeightsEqual();
	else if (sc == "INV-EIGEN" || sc == "INV_EIGEN" || sc == "INVEIGEN")
		w = modeWeightsInvEigen(m);
	else if (sc == "M") w = modeWeightsM(m);
	else if (sc == "EIGEN") w = modeWeightsEigen(m);
	else throw std::invalid_argument("unknown mode-weight scheme: " + scheme);

	double norm = 0.0;
	for (double x : w) {
		if (!(x >= 0.0) || !std::isfinite(x))
			throw std::invalid_argument("mode weights must be finite and non-negative");
		norm += x;
	}
	if (!(norm > 0.0)) throw std::invalid_argument("all mode weights are zero");
	for (double& x : w) x /= norm;
	return w;
}

inline PrecountedTriplets buildModelPrecountedTriplets(
		PairJointCounts const& pjc,
		SpectralDNAModel const& model,
		std::array<double, 3> const& modeWeights,
		bool pairVotes = false) {
	const size_t n = pjc.nTaxa;
	PrecountedTriplets pt;
	pt.nTaxa = n;
	pt.votes.assign(n * n * n, array<double, 3>{ 0.0, 0.0, 0.0 });
	pt.voteSquares.assign(n * n * n, array<double, 3>{ 0.0, 0.0, 0.0 });
	if (n < 3) return pt;

	// Kernel tables ker[r][x_a * 4 + x_b] = psi_r(x_a) * psi_r(x_b).
	double ker[3][16];
	for (int r = 0; r < 3; ++r)
		for (int x = 0; x < 4; ++x)
			for (int y = 0; y < 4; ++y)
				ker[r][(x << 2) | y] = model.psi[r][x] * model.psi[r][y];

	// Pairwise mode correlations F_r(a,b) = sum_sites psi_r(x_a) psi_r(x_b).
	vector<array<double, 3> > pairF(n * n, array<double, 3>{ 0.0, 0.0, 0.0 });
	if (pairVotes) {
		// Non-negative raw pair votes: shift combined kernel by a global constant
		// so K(x,y)+C >= 0; tree ranking is unchanged (constant per triple).
		double kern[16];
		double kmin = 0.0;
		for (int idx = 0; idx < 16; ++idx) {
			double v = 0.0;
			for (int r = 0; r < 3; ++r) v += modeWeights[r] * ker[r][idx];
			kern[idx] = v;
			kmin = std::min(kmin, v);
		}
		const double offset = -kmin;
		for (int idx = 0; idx < 16; ++idx) kern[idx] += offset;
		for (size_t a = 0; a < n; ++a) {
			for (size_t b = a + 1; b < n; ++b) {
				auto const& c = pjc.joint[a * n + b];
				double f = 0.0;
				for (int idx = 0; idx < 16; ++idx)
					f += c[(size_t)idx] * kern[idx];
				pairF[a * n + b] = { f, 0.0, 0.0 };
			}
		}
	}
	else {
		for (size_t a = 0; a < n; ++a) {
			for (size_t b = a + 1; b < n; ++b) {
				auto const& c = pjc.joint[a * n + b];
				array<double, 3> f{ 0.0, 0.0, 0.0 };
				for (int idx = 0; idx < 16; ++idx) {
					double v = c[(size_t)idx];
					if (v == 0.0) continue;
					f[0] += v * ker[0][idx];
					f[1] += v * ker[1][idx];
					f[2] += v * ker[2][idx];
				}
				pairF[a * n + b] = f;
			}
		}
	}

	if (pairVotes) {
		for (size_t a = 0; a < n; ++a) {
			for (size_t b = a + 1; b < n; ++b) {
				double Fab = pairF[a * n + b][0];
				for (size_t c = b + 1; c < n; ++c) {
					double Fac = pairF[a * n + c][0];
					double Fbc = pairF[b * n + c][0];
					pt.canonical(a, b, c) = { Fab, Fac, Fbc };
					pt.canonicalSq(a, b, c) = { Fab, Fac, Fbc };
				}
			}
		}
	}
	else {
		for (size_t a = 0; a < n; ++a) {
			for (size_t b = a + 1; b < n; ++b) {
				auto const& Fab = pairF[a * n + b];
				for (size_t c = b + 1; c < n; ++c) {
					auto const& Fac = pairF[a * n + c];
					auto const& Fbc = pairF[b * n + c];
					double q0 = 0.0, q1 = 0.0, q2 = 0.0;
					for (int r = 0; r < 3; ++r) {
						const double w = modeWeights[r];
						q0 += w * (Fab[r] - 0.5 * (Fac[r] + Fbc[r]));
						q1 += w * (Fac[r] - 0.5 * (Fab[r] + Fbc[r]));
						q2 += w * (Fbc[r] - 0.5 * (Fab[r] + Fac[r]));
					}
					pt.canonical(a, b, c) = { q0, q1, q2 };
				}
			}
		}
	}
	return pt;
}

// Triplet weights for zero-sum (centered) model votes.
//   scheme = "centered" : shift by -min and apply original Z^2 (default)
//            "square"   : weight = max(0, max_vote)^2
//            "none"     : uniform weights
inline TripletWeights tripletWeightsFromCenteredPrecounted(
		PrecountedTriplets const& pt, std::string scheme = "centered") {
	for (char& c : scheme) if (c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');
	TripletWeights tw;
	size_t n = pt.nTaxa;
	tw.nTaxa = n;
	tw.w.assign(n * n * n, 0.0);
	for (size_t a = 0; a < n; ++a) {
		for (size_t b = a + 1; b < n; ++b) {
			for (size_t c = b + 1; c < n; ++c) {
				auto const& q = pt.canonical(a, b, c);
				double w = 0.0;
				if (scheme == "NONE") {
					w = 1.0;
				}
				else if (scheme == "SQUARE") {
					double mx = std::max(q[0], std::max(q[1], q[2]));
					w = (mx > 0.0) ? mx * mx : 0.0;
				}
				else {
					double mn = std::min(q[0], std::min(q[1], q[2]));
					double r0 = q[0] - mn, r1 = q[1] - mn, r2 = q[2] - mn;
					double sum = r0 + r1 + r2;
					w = (sum > 0.0) ? z2Weight(r0, r1, r2, sum) : 0.0;
				}
				tw.setSymmetric(a, b, c, w);
			}
		}
	}
	return tw;
}

} // namespace wtriper

#endif // WTRIPER_MODEL_VOTES_HPP
