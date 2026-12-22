#ifndef WTRIPER_SUPPORT_HPP
#define WTRIPER_SUPPORT_HPP

// =============================================================================
//  Rooted-triplet (RT) support
//
//  One postorder DP pass over the rooted tree.  For an internal node v with
//  children L and R, at a single site:
//
//    concordant(v) = sum_{s!=t} [ C(n_s^L,2) n_t^R + n_s^L C(n_t^R,2) ]
//        site votes for a rooted triplet resolved at v (majority-equality
//        pair is wholly inside one child, odd leaf in the other child)
//
//    discordant(v) = sum_{s!=t} [ n_s^L n_t^L n_s^R + n_s^L n_s^R n_t^R ]
//        site votes crossing the split (the equal pair is one leaf from L
//        and one leaf from R)
//
//  n_s^L is the count of base s among leaves of L.  All-identical and
//  all-distinct patterns abstain.  Every site is multiplied by
//  data.siteWeight(global position) (vertical weights); with uniform weights
//  this reduces to the unweighted counters N_v^conc / N_v^disc.
//
//  For each internal node the function annotates
//      RT_CONCORDANT, RT_DISCORDANT, RT_SUPPORT = conc / (conc + disc)
//  and returns the summed counters (sum of concordant = the total tree
//  concordance score of the current tree).
// =============================================================================

#include "data.hpp"

namespace wtriper {

static inline std::string const RT_CONCORDANT = "RT_CONCORDANT";
static inline std::string const RT_DISCORDANT = "RT_DISCORDANT";
static inline std::string const RT_SUPPORT = "RT_SUPPORT";

struct RTSupportEntry {
	double concordant = 0.0;
	double discordant = 0.0;
	double total() const noexcept { return concordant + discordant; }
	double fraction() const noexcept { return total() > 0.0 ? concordant / total() : 0.0; }
};

struct RTSupportResult {
	vector<RTSupportEntry> byNode; // indexed in preorder of tree nodes
	double totalConcordant = 0.0;
	double totalDiscordant = 0.0;
	double score() const noexcept { return totalConcordant; }
};

template<class DataClass>
RTSupportResult computeRTSupport(common::AnnotatedBinaryTree& tree,
                                 DataClass const& data,
                                 bool useSiteWeights = true) {
	using Tree = common::AnnotatedBinaryTree;

	vector<Tree::Node*> nodes = detail::preorder(tree);
	size_t nNodes = nodes.size();
	RTSupportResult res;
	res.byNode.assign(nNodes, RTSupportEntry{});
	if (nNodes == 0) return res;

	std::unordered_map<Tree::Node*, size_t> nodeId;
	nodeId.reserve(nNodes * 2);
	for (size_t i = 0; i < nNodes; ++i) nodeId[nodes[i]] = i;

	vector<size_t> lc(nNodes, (size_t)-1), rc(nNodes, (size_t)-1);
	vector<bool> isLeaf(nNodes, false);
	vector<size_t> leafTaxon(nNodes, (size_t)-1);
	for (size_t i = 0; i < nNodes; ++i) {
		Tree::Node* nd = nodes[i];
		if (nd->isLeaf()) {
			isLeaf[i] = true;
			leafTaxon[i] = nd->get<size_t>(Tree::LEAF_ID);
		}
		else {
			lc[i] = nodeId[nd->leftChild()];
			rc[i] = nodeId[nd->rightChild()];
		}
	}

	vector<array<long long, 4> > siteCnt(nNodes);

	for (auto const& e : data.elements) {
		for (size_t j = 0; j < (size_t)e.nPos; ++j) {
			for (auto& a : siteCnt) a = { 0, 0, 0, 0 };

			// leaves
			for (size_t i = 0; i < nNodes; ++i) {
				if (!isLeaf[i]) continue;
				size_t t = leafTaxon[i];
				if (e.hasTaxon(t)) {
					size_t row = (size_t)e.taxon2row[t];
					auto const& c = e.cnts[row][j];
					siteCnt[i] = { (long long)c[0], (long long)c[1], (long long)c[2], (long long)c[3] };
				}
			}

			double sw = useSiteWeights ? data.siteWeight(e.iGenomePosBegin + (index_t)j) : 1.0;

			// reverse preorder = children before parent
			for (size_t ii = nNodes; ii-- > 0; ) {
				if (isLeaf[ii]) continue;
				size_t a = lc[ii], b = rc[ii];
				auto const& L = siteCnt[a];
				auto const& R = siteCnt[b];
				long long sL = L[0] + L[1] + L[2] + L[3];
				long long sR = R[0] + R[1] + R[2] + R[3];
				long long conc = 0, disc = 0;
				for (int s = 0; s < 4; ++s) {
					conc += L[s] * (L[s] - 1) / 2 * (sR - R[s])
					      + R[s] * (R[s] - 1) / 2 * (sL - L[s]);
					disc += L[s] * R[s] * ((sL - L[s]) + (sR - R[s]));
				}
				res.byNode[ii].concordant += sw * (double)conc;
				res.byNode[ii].discordant += sw * (double)disc;
				res.totalConcordant += sw * (double)conc;
				res.totalDiscordant += sw * (double)disc;
				for (int k = 0; k < 4; ++k) siteCnt[ii][k] = L[k] + R[k];
			}
		}
	}

	// annotate tree nodes (double attributes so displaySimpleNewick can print them)
	for (size_t i = 0; i < nNodes; ++i) {
		if (isLeaf[i]) continue;
		Tree::Node* nd = nodes[i];
		nd->set<double>(RT_CONCORDANT, res.byNode[i].concordant);
		nd->set<double>(RT_DISCORDANT, res.byNode[i].discordant);
		nd->set<double>(RT_SUPPORT, res.byNode[i].fraction());
	}
	return res;
}

} // namespace wtriper

#endif // WTRIPER_SUPPORT_HPP
