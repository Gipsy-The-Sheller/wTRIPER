#ifndef WTRIPER_SCORE_HPP
#define WTRIPER_SCORE_HPP

// =============================================================================
//  Rooted-triplet (three-leaf) stepwise scoring
//
//  TripletColor<Attributes> implements ASTER2's STEPWISE_COLORABLE interface,
//  so it plugs directly into ASTER2's StepwiseColorPlacement (recursive
//  random insertion + optimalPlacementSubtree DP) and any future stepwise
//  search driver.
//
//  Color convention used by StepwiseColorPlacement:
//    on every score evaluation, for the internal node under consideration:
//      color 2 = leaves of its left child group
//      color 1 = leaves of its right child group
//      color 0 = leaves outside that node (irrelevant to the node's rooted
//                triplets)
//
//  For a node v with child groups L (color 2) and R (color 1), the rooted
//  three-leaf score is the number of site votes whose majority-equality pair
//  lies wholly inside one child and whose odd leaf lies in the other child:
//
//    score_v = sum_{s != t} [ C(n_s^L, 2) n_t^R + n_s^L C(n_t^R, 2) ]
//
//  where n_s^L is the count of base s among the leaves of L.  Summing
//  score_v over all internal nodes v (including the root) is the total
//  rooted-triplet concordance score of the tree, i.e. the weighted-MaxRTC
//  style objective of wTRIPER (with unit 3-leaf weights here; per-triplet
//  weights are handled in weights.hpp / the weighted scorer extension).
// =============================================================================

#include "stepwise_colorable.hpp"
#include "data.hpp"

namespace wtriper {

template<class Attributes> class TripletColor;

template<class Attributes>
using TripletSharedData = SharedConstDataT<TripletColor<Attributes> >;

template<class Attributes> class TripletColor {
public:
	using score_t = typename Attributes::score_t;
	using index_t = typename Attributes::index_t;
	using cnt_taxon_t = typename Attributes::cnt_taxon_t;
	using cnt_t = typename Attributes::cnt_t;
	using cnt4_t = typename Attributes::cnt4_t;

	using SharedConstData = TripletSharedData<Attributes>;

	static inline bool constexpr IS_ROOTED = true;
	static inline score_t constexpr ZERO = Attributes::ZERO;
	static inline score_t constexpr EPSILON = Attributes::EPSILON;

private:
	SharedConstData const& sharedData;
	// colorCnts[iGenomePos][iColor][iNucleotide], iColor in {0,1,2}
	vector<array<array<cnt_t, 4>, 3> > colorCnts;

	template<bool isSet>
	inline void elementSetOrClearTaxonColor(size_t iElement, size_t iTaxon, size_t iColor) noexcept {
		typename SharedConstData::Element const& e = sharedData.elements[iElement];
		if (!e.hasTaxon(iTaxon)) return;
		size_t row = (size_t)e.taxon2row[iTaxon];
		for (index_t j = 0; j < e.nPos; ++j) {
			size_t pos = (size_t)(e.iGenomePosBegin + j);
			for (int b = 0; b < 4; ++b) {
				cnt_t c = (cnt_t)e.cnts[row][(size_t)j][b];
				if constexpr (isSet) colorCnts[pos][iColor][b] += c;
				else colorCnts[pos][iColor][b] -= c;
			}
		}
	}

	static inline cnt4_t choose2(cnt4_t x) noexcept { return x * (x - 1) / 2; }

	// Rooted-triplet witness count at one site for child groups L and R.
	inline static score_t siteScore(array<cnt_t, 4> const& L, array<cnt_t, 4> const& R) noexcept {
		cnt4_t sL = (cnt4_t)L[0] + L[1] + L[2] + L[3];
		cnt4_t sR = (cnt4_t)R[0] + R[1] + R[2] + R[3];
		cnt4_t conc = 0;
		for (int s = 0; s < 4; ++s) {
			conc += choose2(L[s]) * (sR - (cnt4_t)R[s]);
			conc += choose2(R[s]) * (sL - (cnt4_t)L[s]);
		}
		return (score_t)conc;
	}

public:
	TripletColor(SharedConstData const& data) noexcept
		: sharedData(data), colorCnts((size_t)data.nGenomePos) {}

	void elementSetTaxonColor(size_t iElement, size_t iTaxon, size_t iColor) noexcept {
		elementSetOrClearTaxonColor<true>(iElement, iTaxon, iColor);
	}

	void elementClearTaxonColor(size_t iElement, size_t iTaxon, size_t iColor) noexcept {
		elementSetOrClearTaxonColor<false>(iElement, iTaxon, iColor);
	}

	void elementClearAndSetTaxonColor(size_t iElement, size_t iTaxon, size_t iColor, size_t jColor) noexcept {
		elementSetOrClearTaxonColor<false>(iElement, iTaxon, iColor);
		elementSetOrClearTaxonColor<true>(iElement, iTaxon, jColor);
	}

	// Per-element rooted-triplet node score under the current coloring.
	score_t elementScore(size_t iElement) const noexcept {
		typename SharedConstData::Element const& e = sharedData.elements[iElement];
		index_t begin = e.iGenomePosBegin;
		index_t n = e.nPos;
		score_t res = 0;
		// Fast path: unit site weights (siteWeights empty) -> no per-site branch.
		if (sharedData.siteWeights.size() != (size_t)sharedData.nGenomePos) {
			for (index_t j = 0; j < n; ++j) {
				size_t pos = (size_t)(begin + j);
				res += siteScore(colorCnts[pos][1], colorCnts[pos][2]);
			}
		}
		else {
			for (index_t j = 0; j < n; ++j) {
				index_t gpos = begin + j;
				double w = sharedData.siteWeight(gpos);
				if (w == 0) continue;
				res += w * siteScore(colorCnts[(size_t)gpos][1], colorCnts[(size_t)gpos][2]);
			}
		}
		return res;
	}
};

// Compile-time check: TripletColor must satisfy ASTER2's stepwise interface.
static_assert(stepwise_colorable::STEPWISE_COLORABLE<TripletColor<DefaultColorAttributes> >,
              "TripletColor must satisfy STEPWISE_COLORABLE");

} // namespace wtriper

#endif // WTRIPER_SCORE_HPP
