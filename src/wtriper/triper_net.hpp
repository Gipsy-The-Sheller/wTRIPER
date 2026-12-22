#ifndef WTRIPER_TRIPER_NET_HPP
#define WTRIPER_TRIPER_NET_HPP

// =============================================================================
//  TRIPER_NET (experimental): level-1 reticulation detection from rooted
//  triplet CF asymmetries on a fixed rooted species tree.
//
//  Idea:
//    For a taxon triple {a,b,c}, let the species tree display one rooted
//    topology.  Under pure MSC(+JC69 symmetry), the two discordant rooted
//    topologies have equal expected frequency (tCF2 = tCF3).
//    A single level-1 reticulation between clades A and B (displayed trees
//    T0 = (B,(A,C)) and T1 = ((A,B),C), for example) makes exactly the triples
//    {a in A, b in B, c outside A U B} asymmetric: one discordant topology,
//    here ((a,b)|c), is in excess.  The cherry pair of the excess topology is
//    therefore the pair of clades exchanging genes.
//
//  Heuristic implemented here:
//    1. Count votes for every unordered taxon triple (PrecountedTriplets).
//    2. For each triple, compare the two discordant rooted topologies:
//         delta = |N_d1 - N_d2| / N,
//         z = |N_d1 - N_d2| / sqrt(Q_d1 + Q_d2)
//       where Q_i is the sum of squared site weights voting topology i
//       (site-level variance proxy; equals N_i for unit site weights), and
//       keep triples passing (minAbsDelta, minZ, minTotal).  The cherry pair
//       of the excess topology gives an "excess pair" {x,y}; the remaining
//       taxon z is the third/outgroup taxon.
//    3. Enumerate candidate branches (clades) of the species tree (all non-root
//       nodes, including leaves); for each disjoint clade pair (A,B), score the
//       total |delta| of asymmetric triples whose excess pair crosses A,B and
//       whose third taxon lies outside A U B.
//    4. Return the best-scoring clade pair as the putative reticulation edge
//       (rectangle) between the two branches.
//
//  This is an experimental heuristic, not a calibrated NANUQ+-style test:
//    - z here is the site-level normal approximation for one vote per triplet
//      (valid for haploid one-sequence-per-taxon data); correlated sites/loci
//      and multi-copy counts need block bootstrap / effective sample sizes;
//    - substitution/rate/model asymmetry can also create tCF2 != tCF3;
//    - only one level-1 reticulation is localized (best clade pair); multiple
//      or overlapping reticulations are not modeled yet.
// =============================================================================

#include "data.hpp"
#include "triplets.hpp"

namespace wtriper {

struct TriperNetOptions {
	double minAbsDelta = 0.02; // minimum |tCF2 - tCF3| effect size
	double minZ = 3.0;         // minimum |z| (site-level normal approx)
	double minTotal = 100.0;   // minimum informative vote counts for a triple
};

struct TriperNetTriple {
	size_t a = 0, b = 0, c = 0; // canonical sorted triple
	size_t pairX = 0, pairY = 0; // cherry pair of the excess discordant topology
	size_t third = 0;            // remaining taxon
	double delta = 0.0;          // signed? magnitude below; here >0 magnitude
	double z = 0.0;
	double total = 0.0;
};

struct TriperNetResult {
	bool found = false;
	size_t nodeA = (size_t)-1, nodeB = (size_t)-1; // indices in preorder
	vector<size_t> cladeA, cladeB;                 // taxon IDs in each branch
	string cladeALabel, cladeBLabel;
	double score = 0.0;        // sum |delta| over supporting triples
	size_t nSupport = 0;
	double meanAbsDelta = 0.0;
	vector<TriperNetTriple> signals; // supporting asymmetric triples
};

namespace detail {

inline void collectSubtreeTaxa(common::AnnotatedBinaryTree::Node* nd,
                               common::AnnotatedBinaryTree::Node* root,
                               vector<size_t>& out) {
	using Tree = common::AnnotatedBinaryTree;
	if (nd->isLeaf()) {
		out.push_back(nd->get<size_t>(Tree::LEAF_ID));
		return;
	}
	(void)root;
	collectSubtreeTaxa(nd->leftChild(), root, out);
	collectSubtreeTaxa(nd->rightChild(), root, out);
}

inline string joinTaxonLabels(vector<size_t> const& taxa) {
	string s;
	for (size_t i = 0; i < taxa.size(); ++i) {
		if (i) s += ",";
		s += common::taxonName2ID[taxa[i]];
	}
	return s;
}

} // namespace detail

// Experimental level-1 reticulation inference (best clade pair).
template<class DataClass>
TriperNetResult inferTriperNet(common::AnnotatedBinaryTree& tree,
                               DataClass const& data,
                               TriperNetOptions const& opt = {}) {
	using Tree = common::AnnotatedBinaryTree;
	TriperNetResult res;
	size_t nTaxa = data.nTaxa();
	if (nTaxa < 3) return res;

	// preorder nodes and leaf depth / lca helpers
	vector<Tree::Node*> nodes = detail::preorder(tree);
	size_t nNodes = nodes.size();
	std::unordered_map<Tree::Node*, size_t> nodeId;
	nodeId.reserve(nNodes * 2);
	for (size_t i = 0; i < nNodes; ++i) nodeId[nodes[i]] = i;

	vector<size_t> par(nNodes, (size_t)-1), depth(nNodes, 0);
	vector<bool> isLeaf(nNodes, false);
	vector<size_t> leafTaxon(nNodes, (size_t)-1);
	vector<size_t> taxonNode(nTaxa, (size_t)-1);
	Tree::Node* rootNode = tree.root();
	for (size_t i = 0; i < nNodes; ++i) {
		Tree::Node* nd = nodes[i];
		if (nd->isLeaf()) {
			isLeaf[i] = true;
			leafTaxon[i] = nd->get<size_t>(Tree::LEAF_ID);
			if (leafTaxon[i] < nTaxa) taxonNode[leafTaxon[i]] = i;
		}
		if (nd != rootNode) {
			par[i] = nodeId.at(nd->parent());
			depth[i] = depth[par[i]] + 1; // preorder: parent already processed
		}
	}

	auto lcaIdx = [&](size_t u, size_t v) {
		while (depth[u] > depth[v]) u = par[u];
		while (depth[v] > depth[u]) v = par[v];
		while (u != v) { u = par[u]; v = par[v]; }
		return u;
	};
	auto lcaDepth = [&](size_t ta, size_t tb) {
		if (ta >= nTaxa || tb >= nTaxa) return (size_t)0;
		if (taxonNode[ta] == (size_t)-1 || taxonNode[tb] == (size_t)-1)
			return (size_t)0;
		return (size_t)depth[lcaIdx(taxonNode[ta], taxonNode[tb])];
	};

	// pairwise LCA depths
	vector<vector<size_t> > pairDepth(nTaxa, vector<size_t>(nTaxa, 0));
	for (size_t i = 0; i < nTaxa; ++i)
		for (size_t j = i + 1; j < nTaxa; ++j)
			pairDepth[i][j] = pairDepth[j][i] = lcaDepth(i, j);

	// Pre-counted site votes for every unordered triple.
	auto pt = buildPrecountedTriplets<DataClass>(data);

	// collect significantly asymmetric triples; excess pair = cherry of excess topology
	vector<TriperNetTriple> asym;
	for (size_t a = 0; a < nTaxa; ++a) {
		for (size_t b = a + 1; b < nTaxa; ++b) {
			for (size_t c = b + 1; c < nTaxa; ++c) {
				if (taxonNode[a] == (size_t)-1 || taxonNode[b] == (size_t)-1 ||
				    taxonNode[c] == (size_t)-1) continue;
				auto const& qv = pt.canonical(a, b, c);
				double tot = qv[0] + qv[1] + qv[2];
				if (tot < opt.minTotal) continue;
				// species-tree restricted topology: pair with deepest LCA
				size_t dab = pairDepth[a][b], dac = pairDepth[a][c], dbc = pairDepth[b][c];
				int treeIdx;
				if (dab >= dac && dab >= dbc) treeIdx = 0;       // ab|c
				else if (dac >= dab && dac >= dbc) treeIdx = 1;  // ac|b
				else treeIdx = 2;                                // bc|a
				// d1,d2 are the two indices != treeIdx
				int d1 = 0, d2 = 1;
				if (treeIdx == 0) { d1 = 1; d2 = 2; }
				else if (treeIdx == 1) { d1 = 0; d2 = 2; }
				else { d1 = 0; d2 = 1; }
				double diff = qv[d1] - qv[d2];
				double ad = std::fabs(diff) / tot;
				auto const& sq = pt.canonicalSq(a, b, c);
				double varProxy = sq[d1] + sq[d2];
				double z = (varProxy > 0.0)
					? std::fabs(diff) / std::sqrt(varProxy) : 0.0;
				if (ad < opt.minAbsDelta || z < opt.minZ) continue;
				int ex = (diff >= 0) ? d1 : d2;
				size_t x, y, zt;
				if (ex == 0) { x = a; y = b; zt = c; }
				else if (ex == 1) { x = a; y = c; zt = b; }
				else { x = b; y = c; zt = a; }
				TriperNetTriple t;
				t.a = a; t.b = b; t.c = c;
				t.pairX = x; t.pairY = y; t.third = zt;
				t.delta = ad; t.z = z; t.total = tot;
				asym.push_back(t);
			}
		}
	}
	if (asym.empty()) return res;

	// descendant taxon sets for every non-root node (candidate branches)
	vector<vector<char> > clade(nNodes, vector<char>(nTaxa, 0));
	vector<vector<size_t> > cladeList(nNodes);
	for (size_t ii = nNodes; ii-- > 0; ) {
		if (isLeaf[ii]) {
			size_t t = leafTaxon[ii];
			if (t < nTaxa) { clade[ii][t] = 1; cladeList[ii].push_back(t); }
		}
		else {
			for (Tree::Node* ch : { nodes[ii]->leftChild(), nodes[ii]->rightChild() }) {
				size_t ci = nodeId.at(ch);
				for (size_t t = 0; t < nTaxa; ++t) {
					if (clade[ci][t]) { clade[ii][t] = 1; }
				}
			}
			for (size_t t = 0; t < nTaxa; ++t) if (clade[ii][t]) cladeList[ii].push_back(t);
		}
	}

	vector<size_t> cand;
	for (size_t i = 0; i < nNodes; ++i)
		if (nodes[i] != rootNode) cand.push_back(i);

	double bestScore = 0.0;
	size_t bestI = (size_t)-1, bestJ = (size_t)-1;
	size_t bestSize = (size_t)-1;

	for (size_t ii = 0; ii < cand.size(); ++ii) {
		size_t i = cand[ii];
		for (size_t jj = ii + 1; jj < cand.size(); ++jj) {
			size_t j = cand[jj];
			bool disjoint = true;
			for (size_t t = 0; t < nTaxa; ++t) {
				if (clade[i][t] && clade[j][t]) { disjoint = false; break; }
			}
			if (!disjoint) continue;
			double score = 0.0;
			for (auto const& t : asym) {
				bool split =
					(clade[i][t.pairX] && clade[j][t.pairY]) ||
					(clade[i][t.pairY] && clade[j][t.pairX]);
				if (!split) continue;
				if (clade[i][t.third] || clade[j][t.third]) continue;
				score += t.delta;
			}
			if (score <= 0.0) continue;
			size_t sz = cladeList[i].size() + cladeList[j].size();
			if (score > bestScore + 1e-12 ||
			    (std::fabs(score - bestScore) <= 1e-12 && sz < bestSize)) {
				bestScore = score; bestI = i; bestJ = j; bestSize = sz;
			}
		}
	}

	if (bestI == (size_t)-1) return res;
	res.found = true;
	res.nodeA = bestI; res.nodeB = bestJ;
	res.cladeA = cladeList[bestI]; res.cladeB = cladeList[bestJ];
	res.cladeALabel = detail::joinTaxonLabels(res.cladeA);
	res.cladeBLabel = detail::joinTaxonLabels(res.cladeB);
	res.score = bestScore;
	for (auto const& t : asym) {
		bool split =
			(clade[bestI][t.pairX] && clade[bestJ][t.pairY]) ||
			(clade[bestI][t.pairY] && clade[bestJ][t.pairX]);
		if (!split) continue;
		if (clade[bestI][t.third] || clade[bestJ][t.third]) continue;
		res.signals.push_back(t);
	}
	res.nSupport = res.signals.size();
	double sumD = 0.0;
	for (auto const& t : res.signals) sumD += t.delta;
	res.meanAbsDelta = res.signals.empty() ? 0.0 : sumD / (double)res.signals.size();
	return res;
}

inline string triperNetReport(TriperNetResult const& r) {
	std::ostringstream os;
	if (!r.found) { os << "[TRIPER_NET] no significant asymmetric clade pair found\n"; return os.str(); }
	os << "[TRIPER_NET] putative reticulation between branches A={" << r.cladeALabel
	   << "} and B={" << r.cladeBLabel << "}\n"
	   << "  support=" << r.nSupport << " triples, score(sum|delta|)=" << r.score
	   << ", mean|delta|=" << r.meanAbsDelta << "\n";
	return os.str();
}

} // namespace wtriper

#endif // WTRIPER_TRIPER_NET_HPP
