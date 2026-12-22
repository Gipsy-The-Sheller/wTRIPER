#ifndef WTRIPER_TRIPLETS_HPP
#define WTRIPER_TRIPLETS_HPP

// =============================================================================
//  Pre-counted rooted triplets + triplet-multiplier injection
//
//  MRTSST is a relative objective (argmax over rooted trees), so horizontal
//  weighting can be injected at two different places:
//
//    (1) inside rooted-triplet concordance computation
//        -> site/pattern weights (SharedConstData::siteWeights, and any
//           pattern-class weighting added later) change the estimated vote
//           counts x_{abc}^{topo} themselves;
//        -> implemented in score.hpp (TripletColor) and support.hpp.
//
//    (2) as multipliers on pre-counted triplets (this file)
//        -> build the site-vote table x_{abc}^{topo} once, then a per-triplet
//           weight w_{abc} multiplies each pre-counted triplet's contribution:
//              Score_w(T) = sum_{{a,b,c}} w_{abc} * x_{abc}^{T|{a,b,c}} .
//        -> w_{abc} does not change the within-triplet vote ratios; it only
//           reweights triplets relative to each other.  It is a linear
//           rescaling of the tree objective and can be injected after the
//           alignment scan (search then decouples from L).
// =============================================================================

#include "data.hpp"
#include "weights.hpp"

namespace wtriper {

// For each unordered triple a < b < c, three site-vote counts:
//   [0] = votes for ab|c,  [1] = votes for ac|b,  [2] = votes for bc|a.
// `voteSquares` stores the same three entries as sums of squared site weights
// (for unit weights it equals `votes`); it supplies the site-level variance
// proxy |q_i - q_j| / sqrt(voteSquares_i + voteSquares_j) even when vertical
// weights are non-unit.
// Stored densely for the minimal draft (small n); only canonical a<b<c slots
// are filled, read via voteForPair().
struct PrecountedTriplets {
	size_t nTaxa = 0;
	vector<array<double, 3> > votes;       // flat (nTaxa)^3
	vector<array<double, 3> > voteSquares; // sum of sw^2 per topology

	array<double, 3>& canonical(size_t a, size_t b, size_t c) noexcept {
		return votes[(a * nTaxa + b) * nTaxa + c];
	}
	array<double, 3> const& canonical(size_t a, size_t b, size_t c) const noexcept {
		return votes[(a * nTaxa + b) * nTaxa + c];
	}
	array<double, 3>& canonicalSq(size_t a, size_t b, size_t c) noexcept {
		return voteSquares[(a * nTaxa + b) * nTaxa + c];
	}
	array<double, 3> const& canonicalSq(size_t a, size_t b, size_t c) const noexcept {
		return voteSquares[(a * nTaxa + b) * nTaxa + c];
	}
};

template<class DataClass>
PrecountedTriplets buildPrecountedTriplets(DataClass const& data) {
	PrecountedTriplets pt;
	pt.nTaxa = data.nTaxa();
	size_t n = pt.nTaxa;
	pt.votes.assign(n * n * n, array<double, 3>{ 0.0, 0.0, 0.0 });
	pt.voteSquares.assign(n * n * n, array<double, 3>{ 0.0, 0.0, 0.0 });
	index_t L = data.nGenomePos;
	if (n < 3 || L <= 0) return pt;

	// Pre-extract the majority base per (taxon, site) once: O(n * L).
	// -1 = missing/tied.
	vector<signed char> base(n * (size_t)L, (signed char)-1);
	for (auto const& e : data.elements) {
		for (size_t t = 0; t < n; ++t) {
			if (!e.hasTaxon(t)) continue;
			auto const& row = e.cnts[(size_t)e.taxon2row[t]];
			signed char* dst = base.data() + t * (size_t)L + (size_t)e.iGenomePosBegin;
			for (size_t j = 0; j < (size_t)e.nPos; ++j) {
				dst[j] = (signed char)majorityBaseFromCounts(row[j]);
			}
		}
	}
	bool uniformW = (data.siteWeights.size() != (size_t)L); // empty -> all unit
	const double* sw = uniformW ? nullptr : data.siteWeights.data();

	vector<array<size_t, 3> > triples;
	triples.reserve(n * (n - 1) * (n - 2) / 6);
	for (size_t a = 0; a < n; ++a)
		for (size_t b = a + 1; b < n; ++b)
			for (size_t c = b + 1; c < n; ++c)
				triples.push_back({ a, b, c });
	long long nTriples = (long long)triples.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8)
#endif
	for (long long ti = 0; ti < nTriples; ++ti) {
		size_t a = triples[(size_t)ti][0], b = triples[(size_t)ti][1], c = triples[(size_t)ti][2];
		signed char const* pa = base.data() + a * (size_t)L;
		signed char const* pb = base.data() + b * (size_t)L;
		signed char const* pc = base.data() + c * (size_t)L;
		double q0 = 0.0, q1 = 0.0, q2 = 0.0;
		double s0 = 0.0, s1 = 0.0, s2 = 0.0;
		if (uniformW) {
			for (index_t j = 0; j < L; ++j) {
				int xa = pa[j], xb = pb[j], xc = pc[j];
				if (xa < 0 || xb < 0 || xc < 0) continue;
				if (xa == xb && xb != xc) { q0 += 1.0; s0 += 1.0; }
				else if (xa == xc && xa != xb) { q1 += 1.0; s1 += 1.0; }
				else if (xb == xc && xa != xb) { q2 += 1.0; s2 += 1.0; }
			}
		}
		else {
			for (index_t j = 0; j < L; ++j) {
				int xa = pa[j], xb = pb[j], xc = pc[j];
				if (xa < 0 || xb < 0 || xc < 0) continue;
				double w = sw[j], w2 = w * w;
				if (xa == xb && xb != xc) { q0 += w; s0 += w2; }
				else if (xa == xc && xa != xb) { q1 += w; s1 += w2; }
				else if (xb == xc && xa != xb) { q2 += w; s2 += w2; }
			}
		}
		pt.canonical(a, b, c) = { q0, q1, q2 };
		pt.canonicalSq(a, b, c) = { s0, s1, s2 };
	}
	return pt;
}

// Build symmetric Z^2-style triplet multiplier table from pre-counted votes.
// Uses the same symmetric formulation as wtriper::z2Weight (weights.hpp).
inline TripletWeights tripletWeightsFromPrecounted(PrecountedTriplets const& pt,
                                                   double Leff = 0.0) {
	TripletWeights tw;
	size_t n = pt.nTaxa;
	tw.nTaxa = n;
	tw.w.assign(n * n * n, 0.0);
	for (size_t a = 0; a < n; ++a)
		for (size_t b = a + 1; b < n; ++b)
			for (size_t c = b + 1; c < n; ++c) {
				auto const& q = pt.canonical(a, b, c);
				double qs = q[0] + q[1] + q[2];
				double Le = (Leff > 0.0) ? Leff : qs;
				tw.setSymmetric(a, b, c, z2Weight(q[0], q[1], q[2], Le));
			}
	return tw;
}

// Number of site votes for the rooted topology "xy|z" (x,y are the cherry).
// pt must have been built with the same taxon indexing.
inline double voteForPair(PrecountedTriplets const& pt, size_t x, size_t y, size_t z) noexcept {
	size_t s[3] = { x, y, z };
	std::sort(s, s + 3);
	auto const& v = pt.canonical(s[0], s[1], s[2]);
	size_t lo = std::min(x, y), hi = std::max(x, y);
	if (lo == s[0] && hi == s[1]) return v[0];
	if (lo == s[0] && hi == s[2]) return v[1];
	return v[2]; // {s1, s2} | s0
}

// Evaluate a rooted tree against pre-counted triplets with optional per-triplet
// multipliers w_{abc}.  Every unordered triple is counted exactly once at its
// LCA (postorder DP on node leaf sets).  Complexity O(n^3) per evaluation in
// this minimal draft (replace by (v,u) histogram / prefix sums later).
template<class Tree, class TripletWeightTable>
double treeScoreFromPrecounted(Tree const& tree,
                               PrecountedTriplets const& pt,
                               TripletWeightTable const* tw) {
	vector<typename Tree::Node*> nodes = detail::preorder(tree);
	size_t m = nodes.size();
	if (m == 0) return 0.0;

	std::unordered_map<typename Tree::Node*, size_t> id;
	id.reserve(m * 2);
	for (size_t i = 0; i < m; ++i) id[nodes[i]] = i;

	vector<size_t> lc(m, (size_t)-1), rc(m, (size_t)-1);
	vector<bool> isLeaf(m, false);
	vector<vector<size_t> > leaves(m);

	double score = 0.0;
	for (size_t ii = m; ii-- > 0; ) {
		typename Tree::Node* nd = nodes[ii];
		if (nd->isLeaf()) {
			isLeaf[ii] = true;
			leaves[ii].push_back(nd->template get<size_t>(Tree::LEAF_ID));
			continue;
		}
		lc[ii] = id[nd->leftChild()];
		rc[ii] = id[nd->rightChild()];
		leaves[ii] = leaves[lc[ii]];
		leaves[ii].insert(leaves[ii].end(), leaves[rc[ii]].begin(), leaves[rc[ii]].end());

		auto const& L = leaves[lc[ii]];
		auto const& R = leaves[rc[ii]];
		auto weight = [&](size_t a, size_t b, size_t c) -> double {
			return tw ? (*tw)(a, b, c) : 1.0;
		};
		// pairs inside L, odd leaf in R: (a,b)|c
		for (size_t i = 0; i < L.size(); ++i)
			for (size_t j = i + 1; j < L.size(); ++j)
				for (size_t k = 0; k < R.size(); ++k)
					score += weight(L[i], L[j], R[k]) * voteForPair(pt, L[i], L[j], R[k]);
		// pairs inside R, odd leaf in L: (b,c)|a
		for (size_t i = 0; i < R.size(); ++i)
			for (size_t j = i + 1; j < R.size(); ++j)
				for (size_t k = 0; k < L.size(); ++k)
					score += weight(R[i], R[j], L[k]) * voteForPair(pt, R[i], R[j], L[k]);
	}
	return score;
}

} // namespace wtriper

#endif // WTRIPER_TRIPLETS_HPP
