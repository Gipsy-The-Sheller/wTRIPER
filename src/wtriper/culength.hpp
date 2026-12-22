#ifndef WTRIPER_CULENGTH_HPP
#define WTRIPER_CULENGTH_HPP

// =============================================================================
//  Coalescent-unit (CU) branch lengths from local rooted-triplet CFs
//
//  For every non-root internal node v with parent p, use the LOCAL tripartition
//      A = leaves(left child of v), B = leaves(right child of v),
//      C = leaves(sister of v)   [the other child of p]
//  Every triple (a in A, b in B, c in C) has LCA(a,b)=v and LCA(a,b,c)=p, so
//  its induced rooted-triplet internal branch is exactly edge e=(p,v), with
//  coalescent length
//      x_e = 2 (t_p - t_v) / theta = (t_p - t_v) / (2N)     [theta = 4 N mu].
//
//  Under the pure MSC (gene-tree CFs; or site CFs after substitution
//  correction), for every such triple:
//      tCF1 = 1 - (2/3) e^{-x_e},   tCF2 = tCF3 = (1/3) e^{-x_e}.
//  With local counts N1,N2,N3 (N = N1+N2+N3), the MLE is
//      x_e_hat = -ln( 3 (N2 + N3) / (2 N) )
//               = -ln( (3/2) (1 - tCF1) ).
//  (If N2+N3 = 0 -> x = +inf; if the estimate would be < 0 -> clamp to 0.)
//
//  NOTE: raw site-pattern tCFs are attenuated by substitutions relative to
//  gene-tree tCFs; this estimator is exact for gene-tree tCF inputs and is the
//  effective CU length for uncorrected site tCFs.  A corrected CF hook can be
//  supplied by the caller via the per-node tCF attributes / SU derivation.
//
//  Only internal edges (n-2 of them) have local tripartition CFs; pendant
//  edges and the root edge have no such estimate.
//
//  Substitution-unit (SU) branch lengths
//  -------------------------------------
//  Species-tree SU branch length uses substitutions per site as the time
//  proxy: with theta = 4 N mu and x = 2 Delta / theta (coalescent units),
//      Delta = theta * x / 2 = (3 kappa / 4) * x,   kappa = gamma / lambda_2.
//  Under JC69 (gamma = 4/3, lambda_2 = 2/theta), kappa = 2 theta / 3.
//  The expected *genealogical* branch length inside the edge is a different
//  quantity: E[ell_e] = Delta + (1 - e^{-x}) / lambda_2
//                     = (theta / 2) (x + 1 - e^{-x}).
//  This file's SU estimator follows the user-confirmed species-tree definition
//  Delta; it converts the current effective x (raw site-level local tCF, not
//  yet substitution-attenuation corrected) via Delta = 3 kappa x / 4.
// =============================================================================

#include "tcf.hpp"
#include <limits>
#include <stdexcept>

namespace wtriper {

static inline std::string const CU_LENGTH = "CU_length";
static inline std::string const CU_TCF1 = "CU_tCF1";
static inline std::string const CU_TCF2 = "CU_tCF2";
static inline std::string const CU_TCF3 = "CU_tCF3";
static inline std::string const CU_TOTAL = "CU_total";

static inline std::string const SU_LENGTH = "SU_length";
static inline std::string const SU_KAPPA = "SU_kappa";
static inline std::string const SU_Q = "SU_q";
static inline std::string const SU_TCF1 = "SU_tCF1";
static inline std::string const SU_TCF2 = "SU_tCF2";
static inline std::string const SU_TCF3 = "SU_tCF3";
static inline std::string const SU_TOTAL = "SU_total";

struct CULengthEntry {
	double n1 = 0.0, n2 = 0.0, n3 = 0.0;
	double tCF1 = 0.0, tCF2 = 0.0, tCF3 = 0.0;
	double x = 0.0;     // coalescent-unit length estimate
	bool valid = false; // informative votes exist
	double total() const noexcept { return n1 + n2 + n3; }
};

struct CULengthResult {
	vector<CULengthEntry> byNode; // indexed in detail::preorder(tree)
	size_t nValid = 0;
};

struct SULengthEntry {
	double n1 = 0.0, n2 = 0.0, n3 = 0.0;
	double tCF1 = 0.0, tCF2 = 0.0, tCF3 = 0.0;
	double x = 0.0;     // effective CU length (from raw local tCFs)
	double q = 0.0;     // e^{-x}
	double su = 0.0;    // species-tree branch length Delta = 3 kappa x / 4
	bool valid = false;
	double total() const noexcept { return n1 + n2 + n3; }
};

struct SULengthResult {
	vector<SULengthEntry> byNode; // indexed in detail::preorder(tree)
	size_t nValid = 0;
	double kappa = 0.0;
};

// Convert a CU length x to species-tree SU length under JC69 scaling:
// Delta = theta x / 2 = 3 kappa x / 4 (kappa = gamma / lambda_2 = 2 theta / 3).
inline double suFromCUKappa(double x, double kappa) noexcept {
	return 0.75 * kappa * x;
}
inline double kappaFromThetaJC69(double theta) noexcept {
	return (2.0 / 3.0) * theta;
}

// Compute local-sister tripartition CFs for every non-root internal node and
// estimate its CU branch length (no node annotation yet).
template<class DataClass>
CULengthResult computeLocalCULengths(common::AnnotatedBinaryTree& tree,
                                     DataClass const& data,
                                     bool useSiteWeights = true) {
	using Tree = common::AnnotatedBinaryTree;
	vector<Tree::Node*> nodes = detail::preorder(tree);
	size_t nNodes = nodes.size();
	CULengthResult res;
	res.byNode.assign(nNodes, CULengthEntry{});
	if (nNodes == 0) return res;

	std::unordered_map<Tree::Node*, size_t> nodeId;
	nodeId.reserve(nNodes * 2);
	for (size_t i = 0; i < nNodes; ++i) nodeId[nodes[i]] = i;

	vector<size_t> par(nNodes, (size_t)-1), lc(nNodes, (size_t)-1), rc(nNodes, (size_t)-1);
	vector<bool> isLeaf(nNodes, false);
	vector<size_t> leafTaxon(nNodes, (size_t)-1);
	Tree::Node* rootNode = tree.root();
	for (size_t i = 0; i < nNodes; ++i) {
		Tree::Node* nd = nodes[i];
		if (nd->isLeaf()) {
			isLeaf[i] = true;
			leafTaxon[i] = nd->get<size_t>(Tree::LEAF_ID);
		}
		else {
			lc[i] = nodeId.at(nd->leftChild());
			rc[i] = nodeId.at(nd->rightChild());
		}
		if (nd != rootNode) par[i] = nodeId.at(nd->parent());
	}
	size_t rootId = nodeId.at(rootNode);

	vector<size_t> sib(nNodes, (size_t)-1);
	for (size_t i = 0; i < nNodes; ++i) {
		if (i == rootId || par[i] == (size_t)-1) continue;
		size_t p = par[i];
		sib[i] = (lc[p] == i) ? rc[p] : lc[p];
	}

	vector<array<long long, 4> > sub(nNodes);
	for (auto const& e : data.elements) {
		for (size_t j = 0; j < (size_t)e.nPos; ++j) {
			for (auto& a : sub) a = { 0, 0, 0, 0 };
			for (size_t i = 0; i < nNodes; ++i) {
				if (!isLeaf[i]) continue;
				size_t t = leafTaxon[i];
				if (e.hasTaxon(t)) {
					size_t row = (size_t)e.taxon2row[t];
					auto const& c = e.cnts[row][j];
					sub[i] = { (long long)c[0], (long long)c[1], (long long)c[2], (long long)c[3] };
				}
			}
			for (size_t ii = nNodes; ii-- > 0; ) {
				if (isLeaf[ii]) continue;
				for (int k = 0; k < 4; ++k) sub[ii][k] = sub[lc[ii]][k] + sub[rc[ii]][k];
			}
			double sw = useSiteWeights ? data.siteWeight(e.iGenomePosBegin + (index_t)j) : 1.0;
			for (size_t ii = 0; ii < nNodes; ++ii) {
				if (isLeaf[ii] || ii == rootId || sib[ii] == (size_t)-1) continue;
				auto const& A = sub[lc[ii]];
				auto const& B = sub[rc[ii]];
				auto const& C = sub[sib[ii]];
				long long sA = A[0] + A[1] + A[2] + A[3];
				long long sB = B[0] + B[1] + B[2] + B[3];
				long long sC = C[0] + C[1] + C[2] + C[3];
				double n1 = 0.0, n2 = 0.0, n3 = 0.0;
				for (int s = 0; s < 4; ++s) {
					n1 += (double)A[s] * (double)B[s] * (double)(sC - C[s]);
					n2 += (double)A[s] * (double)C[s] * (double)(sB - B[s]);
					n3 += (double)B[s] * (double)C[s] * (double)(sA - A[s]);
				}
				res.byNode[ii].n1 += sw * n1;
				res.byNode[ii].n2 += sw * n2;
				res.byNode[ii].n3 += sw * n3;
			}
		}
	}

	for (size_t i = 0; i < nNodes; ++i) {
		if (isLeaf[i] || i == rootId || sib[i] == (size_t)-1) continue;
		auto& e = res.byNode[i];
		double N = e.total();
		if (N <= 0.0) continue;
		e.valid = true;
		++res.nValid;
		e.tCF1 = e.n1 / N;
		e.tCF2 = e.n2 / N;
		e.tCF3 = e.n3 / N;
		double pd = (e.n2 + e.n3) / (2.0 * N); // = (1 - tCF1) / 2
		double ex = 3.0 * pd;                  // e^{-x}
		if (ex <= 0.0) e.x = std::numeric_limits<double>::infinity();
		else if (ex >= 1.0) e.x = 0.0;         // sampling noise at the boundary
		else e.x = -std::log(ex);
	}
	return res;
}

inline void annotateCULengths(common::AnnotatedBinaryTree& tree,
                              CULengthResult const& res) {
	using Tree = common::AnnotatedBinaryTree;
	vector<Tree::Node*> nodes = detail::preorder(tree);
	for (size_t i = 0; i < nodes.size() && i < res.byNode.size(); ++i) {
		auto const& e = res.byNode[i];
		if (!e.valid) continue;
		Tree::Node* nd = nodes[i];
		nd->set<double>(CU_LENGTH, e.x);
		nd->set<double>(CU_TCF1, e.tCF1);
		nd->set<double>(CU_TCF2, e.tCF2);
		nd->set<double>(CU_TCF3, e.tCF3);
		nd->set<double>(CU_TOTAL, e.total());
	}
}

// Compute local-sister tripartition CFs and estimate CU branch lengths,
// annotating the tree with CU_* attributes.
template<class DataClass>
CULengthResult estimateCULengths(common::AnnotatedBinaryTree& tree,
                                 DataClass const& data,
                                 bool useSiteWeights = true) {
	CULengthResult res = computeLocalCULengths(tree, data, useSiteWeights);
	annotateCULengths(tree, res);
	return res;
}

// Convert already-computed local CU entries to species-tree SU lengths and
// annotate the tree with SU_* attributes.  The SU scale is Delta = 3 kappa x/4;
// kappa = gamma / lambda_2 (kappa = 2 theta / 3 under JC69).  The input x is
// the current effective CU length (raw site-level tCF, not attenuation-corrected).
inline SULengthResult annotateSULengths(common::AnnotatedBinaryTree& tree,
                                        CULengthResult const& cu,
                                        double kappa) {
	using Tree = common::AnnotatedBinaryTree;
	if (!(kappa > 0.0) || !std::isfinite(kappa))
		throw std::invalid_argument("wTRIPER: kappa must be finite and positive");
	vector<Tree::Node*> nodes = detail::preorder(tree);
	SULengthResult res;
	res.kappa = kappa;
	res.byNode.assign(nodes.size(), SULengthEntry{});
	for (size_t i = 0; i < nodes.size() && i < cu.byNode.size(); ++i) {
		auto const& ce = cu.byNode[i];
		if (!ce.valid) continue;
		auto& e = res.byNode[i];
		e.n1 = ce.n1; e.n2 = ce.n2; e.n3 = ce.n3;
		e.tCF1 = ce.tCF1; e.tCF2 = ce.tCF2; e.tCF3 = ce.tCF3;
		e.x = ce.x;
		e.q = std::isfinite(ce.x) ? std::exp(-ce.x) : 0.0;
		e.su = std::isfinite(ce.x)
			? suFromCUKappa(ce.x, kappa)
			: std::numeric_limits<double>::infinity();
		e.valid = true;
		++res.nValid;
		Tree::Node* nd = nodes[i];
		nd->set<double>(SU_LENGTH, e.su);
		nd->set<double>(SU_KAPPA, kappa);
		nd->set<double>(SU_Q, e.q);
		nd->set<double>(SU_TCF1, e.tCF1);
		nd->set<double>(SU_TCF2, e.tCF2);
		nd->set<double>(SU_TCF3, e.tCF3);
		nd->set<double>(SU_TOTAL, e.total());
	}
	return res;
}

template<class DataClass>
SULengthResult estimateSULengths(common::AnnotatedBinaryTree& tree,
                                 DataClass const& data,
                                 double kappa,
                                 bool useSiteWeights = true) {
	CULengthResult cu = estimateCULengths(tree, data, useSiteWeights);
	return annotateSULengths(tree, cu, kappa);
}

// Newick/NEXUS writer with CU branch lengths on internal edges (and optional
// local tCF annotations).  Pendant edges have no CU estimate and are left
// without length.
inline void writeCUNode(common::AnnotatedBinaryTree::Node* nd,
                        common::AnnotatedBinaryTree::Node* root,
                        bool withTCF, int precision, std::ostream& os) {
	using Tree = common::AnnotatedBinaryTree;
	if (nd->isLeaf()) {
		os << detail::nexusLabel(nd->get<size_t>(Tree::LEAF_ID));
		return;
	}
	os << "(";
	writeCUNode(nd->leftChild(), root, withTCF, precision, os);
	os << ",";
	writeCUNode(nd->rightChild(), root, withTCF, precision, os);
	os << ")";
	if (nd != root && nd->has<double>(CU_LENGTH)) {
		double cu = nd->get<double>(CU_LENGTH);
		if (withTCF && nd->has<double>(CU_TCF1)) {
			os << "[&tCF1=" << detail::fmtCF(nd->get<double>(CU_TCF1), precision)
			   << ",tCF2=" << detail::fmtCF(nd->get<double>(CU_TCF2), precision)
			   << ",tCF3=" << detail::fmtCF(nd->get<double>(CU_TCF3), precision)
			   << ",CU=" << (std::isfinite(cu) ? detail::fmtCF(cu, precision) : std::string("inf"))
			   << "]";
		}
		if (std::isfinite(cu)) os << ":" << detail::fmtCF(cu, precision);
	}
}

inline std::string treeToNewickCU(common::AnnotatedBinaryTree const& tree,
                                  bool withTCF = true, int precision = 6) {
	std::ostringstream os;
	if (!tree.empty()) writeCUNode(tree.root(), tree.root(), withTCF, precision, os);
	os << ";";
	return os.str();
}

inline std::string treeToNexusCU(common::AnnotatedBinaryTree const& tree,
                                 std::string const& treeName = "species_tree_cu",
                                 bool withTCF = true, int precision = 6) {
	std::ostringstream os;
	os << "#NEXUS\nBEGIN TREES;\n  TREE " << treeName << " = [&R] "
	   << treeToNewickCU(tree, withTCF, precision) << "\nEND;\n";
	return os.str();
}

// Newick/NEXUS writer with species-tree SU branch lengths (Delta = 3 kappa x/4)
// on internal edges.  Pendant edges and the root edge have no local-tripartition
// estimate and are left without length.
inline void writeSUNode(common::AnnotatedBinaryTree::Node* nd,
                        common::AnnotatedBinaryTree::Node* root,
                        bool withTCF, int precision, std::ostream& os) {
	using Tree = common::AnnotatedBinaryTree;
	if (nd->isLeaf()) {
		os << detail::nexusLabel(nd->get<size_t>(Tree::LEAF_ID));
		return;
	}
	os << "(";
	writeSUNode(nd->leftChild(), root, withTCF, precision, os);
	os << ",";
	writeSUNode(nd->rightChild(), root, withTCF, precision, os);
	os << ")";
	if (nd != root && nd->has<double>(SU_LENGTH)) {
		double su = nd->get<double>(SU_LENGTH);
		if (withTCF && nd->has<double>(SU_TCF1)) {
			os << "[&tCF1=" << detail::fmtCF(nd->get<double>(SU_TCF1), precision)
			   << ",tCF2=" << detail::fmtCF(nd->get<double>(SU_TCF2), precision)
			   << ",tCF3=" << detail::fmtCF(nd->get<double>(SU_TCF3), precision);
			if (nd->has<double>(CU_LENGTH)) {
				double cu = nd->get<double>(CU_LENGTH);
				os << ",CU=" << (std::isfinite(cu) ? detail::fmtCF(cu, precision)
				                                   : std::string("inf"));
			}
			os << ",SU=" << (std::isfinite(su) ? detail::fmtCF(su, precision)
			                                  : std::string("inf"))
			   << "]";
		}
		if (std::isfinite(su)) os << ":" << detail::fmtCF(su, precision);
	}
}

inline std::string treeToNewickSU(common::AnnotatedBinaryTree const& tree,
                                  bool withTCF = true, int precision = 6) {
	std::ostringstream os;
	if (!tree.empty()) writeSUNode(tree.root(), tree.root(), withTCF, precision, os);
	os << ";";
	return os.str();
}

inline std::string treeToNexusSU(common::AnnotatedBinaryTree const& tree,
                                 std::string const& treeName = "species_tree_su",
                                 bool withTCF = true, int precision = 6) {
	std::ostringstream os;
	os << "#NEXUS\nBEGIN TREES;\n  TREE " << treeName << " = [&R] "
	   << treeToNewickSU(tree, withTCF, precision) << "\nEND;\n";
	return os.str();
}

} // namespace wtriper

#endif // WTRIPER_CULENGTH_HPP
