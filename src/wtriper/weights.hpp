#ifndef WTRIPER_WEIGHTS_HPP
#define WTRIPER_WEIGHTS_HPP

// =============================================================================
//  wTRIPER weighting functions
//
//  Vertical (site-level) axis
//    - Two label-blind linear functionals of the site-pattern distribution
//      (cf. the Iss manuscript): per-site entropy h(lambda) and mean Hamming
//      V_lambda / C(N,2).  They are rate proxies, not topology signals.
//    - Rate bins (equal-count quantile bins on either proxy).
//    - Inverse-variance / matched-filter bin weights  w_b = delta_b / var_b,
//      the linear-statistic optimum for mu_w * sqrt(L) = z * sigma_w.
//    - Applied weights are stored in SharedConstData::siteWeights and read by
//      TripletColor::elementScore and computeRTSupport.
//
//  Horizontal (triplet-level) axis
//    - z2Weight: symmetric, exogenous per-triplet weight
//        w_abc = L_eff * (q_max - 0.5*(q_sum - q_max))^2 / (q_sum - q_max)
//      estimated from the three rooted-triplet vote counts of {a,b,c}; invariant
//      under permutation of the three topologies (does not depend on which one
//      "wins").
//    - fisherTripletWeight: delta / variance matched-filter form.
//    - TripletWeights: minimal nTaxa^3 table (small-n draft only).
// =============================================================================

#include "data.hpp"

namespace wtriper {

// -----------------------------------------------------------------------------
//  Vertical / site-level functionals
// -----------------------------------------------------------------------------

inline double entropyFromFreqs(array<double, 4> const& freq) noexcept {
	double h = 0.0;
	for (double p : freq) if (p > 0.0) h -= p * std::log(p);
	return h;
}

// Mean pairwise Hamming (p-distance) over unordered pairs:
// V_lambda / C(N,2) = (1 - sum_b p_b^2) * N / (N - 1).
inline double meanHammingFromFreqs(array<double, 4> const& freq, size_t N) noexcept {
	if (N <= 1) return 0.0;
	double s2 = 0.0;
	for (double p : freq) s2 += p * p;
	return (1.0 - s2) * (double)N / (double)(N - 1);
}

struct SiteStats {
	double entropy = 0.0;
	double hamming = 0.0;
	double nObs = 0.0;
};

template<class DataClass>
SiteStats siteStats(typename DataClass::Element const& e, size_t iPos) noexcept {
	array<double, 4> c = { 0.0, 0.0, 0.0, 0.0 };
	for (auto const& row : e.cnts) {
		for (int b = 0; b < 4; ++b) c[b] += (double)row[iPos][b];
	}
	double tot = c[0] + c[1] + c[2] + c[3];
	if (tot <= 0.0) return {};
	array<double, 4> f = { c[0] / tot, c[1] / tot, c[2] / tot, c[3] / tot };
	size_t N = (size_t)std::llround(tot);
	return { entropyFromFreqs(f), meanHammingFromFreqs(f, N), tot };
}

enum class RateProxy { Entropy, Hamming };

struct VerticalWeights {
	size_t nBins = 1;
	vector<int> binOfPos;      // [nGenomePos] -> bin index
	vector<double> binWeight;  // [nBins] -> weight

	double weightAt(index_t pos) const noexcept {
		if (pos < 0 || pos >= (index_t)binOfPos.size()) return 1.0;
		int b = binOfPos[(size_t)pos];
		if (b < 0 || (size_t)b >= binWeight.size()) return 1.0;
		return binWeight[(size_t)b];
	}
};

// Equal-count quantile bins of a per-site rate proxy (entropy or mean Hamming).
template<class DataClass>
VerticalWeights buildVerticalWeights(DataClass const& data, size_t nBins = 8,
                                     RateProxy proxy = RateProxy::Entropy) {
	nBins = std::max<size_t>(1, nBins);
	VerticalWeights vw;
	vw.nBins = nBins;
	index_t nPos = data.nGenomePos;
	vw.binOfPos.assign((size_t)nPos, 0);
	vw.binWeight.assign(nBins, 1.0);
	vector<double> val((size_t)nPos, 0.0);

	for (auto const& e : data.elements) {
		for (size_t j = 0; j < (size_t)e.nPos; ++j) {
			SiteStats st = siteStats<DataClass>(e, j);
			val[(size_t)(e.iGenomePosBegin + (index_t)j)] =
				(proxy == RateProxy::Entropy) ? st.entropy : st.hamming;
		}
	}

	vector<size_t> ord((size_t)nPos);
	for (size_t i = 0; i < ord.size(); ++i) ord[i] = i;
	std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return val[a] < val[b]; });
	for (size_t r = 0; r < ord.size(); ++r) {
		size_t b = (ord.empty()) ? 0 : r * nBins / ord.size();
		if (b >= nBins) b = nBins - 1;
		vw.binOfPos[ord[r]] = (int)b;
	}
	return vw;
}

// Matched-filter / inverse-variance bin weights: w_b = delta_b / var_b.
// Normalized to mean 1 over non-empty bins; non-negative entries only.
inline void setFisherBinWeights(VerticalWeights& vw,
                                vector<double> const& delta,
                                vector<double> const& var) noexcept {
	if (vw.binWeight.size() != delta.size() || delta.size() != var.size()) return;
	vector<double> raw(delta.size(), 0.0);
	for (size_t b = 0; b < delta.size(); ++b)
		raw[b] = (var[b] > 0.0) ? std::max(0.0, delta[b]) / var[b] : 0.0;

	size_t nNonEmpty = 0;
	if (!vw.binOfPos.empty()) {
		vector<char> seen(delta.size(), 0);
		for (int b : vw.binOfPos)
			if (b >= 0 && (size_t)b < seen.size()) seen[(size_t)b] = 1;
		for (size_t b = 0; b < delta.size(); ++b) {
			if (seen[b]) ++nNonEmpty;
			else raw[b] = 0.0; // empty bin has no sites -> zero weight
		}
	}
	else {
		// No site-bin assignment available: fall back to positive-variance bins.
		for (size_t b = 0; b < delta.size(); ++b)
			if (var[b] > 0.0) ++nNonEmpty;
	}
	double sum = 0.0;
	for (double w : raw) sum += w;
	if (sum > 0.0 && nNonEmpty > 0) {
		double scale = (double)nNonEmpty / sum;
		for (double& w : raw) w *= scale;
	}
	vw.binWeight = std::move(raw);
}

template<class DataClass>
void applyVerticalWeights(DataClass& data, VerticalWeights const& vw) {
	vector<double> w((size_t)data.nGenomePos, 1.0);
	for (index_t i = 0; i < data.nGenomePos; ++i) w[(size_t)i] = vw.weightAt(i);
	data.setSiteWeights(w);
}

// -----------------------------------------------------------------------------
//  Horizontal / triplet-level weights
// -----------------------------------------------------------------------------

// Symmetric Z^2-style triplet weight.  q0,q1,q2 are vote counts for the three
// rooted topologies on {a,b,c}; the result is invariant under permuting them.
// (Delta = q_max - mean(other two); denominator = sum of the other two.)
inline double z2Weight(double q0, double q1, double q2, double Leff = 1.0) noexcept {
	double sum = q0 + q1 + q2;
	if (sum <= 0.0) return 0.0;
	double mx = std::max(q0, std::max(q1, q2));
	double rest = sum - mx;
	if (rest <= 0.0) return 0.0;
	double delta = mx - 0.5 * rest;
	return Leff * delta * delta / rest;
}

// Matched-filter / Fisher weight delta / variance for one triplet.
inline double fisherTripletWeight(double delta, double var) noexcept {
	return (var > 0.0 && delta > 0.0) ? delta / var : 0.0;
}

// Minimal draft weight table: dense nTaxa^3 doubles (small-n only).
struct TripletWeights {
	size_t nTaxa = 0;
	vector<double> w; // [a*n*n + b*n + c], symmetric in the three indices

	double& at(size_t a, size_t b, size_t c) noexcept {
		return w[(a * nTaxa + b) * nTaxa + c];
	}
	double operator()(size_t a, size_t b, size_t c) const noexcept {
		return w[(a * nTaxa + b) * nTaxa + c];
	}
	void setSymmetric(size_t a, size_t b, size_t c, double val) noexcept {
		at(a, b, c) = at(a, c, b) = at(b, a, c) = at(b, c, a) = at(c, a, b) = at(c, b, a) = val;
	}
};

// Consensus (majority) base from a 4-vector of per-base counts.
// Returns -1 if missing or tied.
inline int majorityBaseFromCounts(array<cnt_taxon_t, 4> const& c) noexcept {
	unsigned best = 0;
	int bi = -1;
	bool tie = false;
	for (int b = 0; b < 4; ++b) {
		if (c[b] > best) { best = c[b]; bi = b; tie = false; }
		else if (c[b] == best && best > 0) tie = true;
	}
	return (best == 0 || tie) ? -1 : bi;
}

// Consensus (majority) base of a taxon at one site.  Returns -1 if missing or tied.
template<class DataClass>
inline int taxonBaseAt(typename DataClass::Element const& e, size_t iTaxon, size_t iPos) noexcept {
	if (!e.hasTaxon(iTaxon)) return -1;
	size_t row = (size_t)e.taxon2row[iTaxon];
	return majorityBaseFromCounts(e.cnts[row][iPos]);
}

// Site votes for the three rooted topologies on {a,b,c}:
//   q[0] = ab|c,  q[1] = ac|b,  q[2] = bc|a.
template<class DataClass>
inline void countTripletVotes(DataClass const& data, size_t a, size_t b, size_t c, double q[3]) {
	q[0] = q[1] = q[2] = 0.0;
	for (auto const& e : data.elements) {
		if (!e.hasTaxon(a) || !e.hasTaxon(b) || !e.hasTaxon(c)) continue;
		auto const& ca = e.cnts[(size_t)e.taxon2row[a]];
		auto const& cb = e.cnts[(size_t)e.taxon2row[b]];
		auto const& cc = e.cnts[(size_t)e.taxon2row[c]];
		for (size_t j = 0; j < (size_t)e.nPos; ++j) {
			int xa = majorityBaseFromCounts(ca[j]);
			int xb = majorityBaseFromCounts(cb[j]);
			int xc = majorityBaseFromCounts(cc[j]);
			if (xa < 0 || xb < 0 || xc < 0) continue;
			double w = data.siteWeight(e.iGenomePosBegin + (index_t)j);
			if (xa == xb && xb != xc) q[0] += w;
			else if (xa == xc && xa != xb) q[1] += w;
			else if (xb == xc && xa != xb) q[2] += w;
		}
	}
}

// Draft estimator of horizontal triplet weights.  Cost O(n^3 * L); to be
// replaced by the (v,u) / tripartition-counter pass for large n.
template<class DataClass>
TripletWeights estimateTripletWeights(DataClass const& data, double Leff = 0.0) {
	size_t n = data.nTaxa();
	TripletWeights tw;
	tw.nTaxa = n;
	tw.w.assign(n * n * n, 0.0);
	for (size_t a = 0; a < n; ++a) {
		for (size_t b = a + 1; b < n; ++b) {
			for (size_t c = b + 1; c < n; ++c) {
				double q[3];
				countTripletVotes<DataClass>(data, a, b, c, q);
				double Le = (Leff > 0.0) ? Leff : (q[0] + q[1] + q[2]);
				tw.setSymmetric(a, b, c, z2Weight(q[0], q[1], q[2], Le));
			}
		}
	}
	return tw;
}

} // namespace wtriper

#endif // WTRIPER_WEIGHTS_HPP
