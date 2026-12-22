#ifndef WTRIPER_TCF_HPP
#define WTRIPER_TCF_HPP

// =============================================================================
//  Complete rooted-triplet concordance factors (tCF1 / tCF2 / tCF3)
//
//  For every non-root internal node v of a rooted binary tree, let
//    L = leaves of left child, R = leaves of right child, O = leaves outside v.
//  Rooted triplets with one leaf from each of (L, R, O) have three possible
//  rooted resolutions:
//      tCF1: (L, R) | O   (concordant with the species-tree node)
//      tCF2: (L, O) | R
//      tCF3: (R, O) | L
//
//  At a site, with base-count vectors A, B, C for L, R, O:
//      N1 = sum_{s != t} A_s B_s C_t = sum_s A_s B_s (|C| - C_s)
//      N2 = sum_{s != t} A_s C_s B_t = sum_s A_s C_s (|B| - B_s)
//      N3 = sum_{s != t} B_s C_s A_t = sum_s B_s C_s (|A| - A_s)
//  and tCF_k(v) = N_k / (N1 + N2 + N3), optionally site-weighted.
//
//  Every rooted triplet has a unique "cherry LCA" node v (the LCA of its
//  majority pair), so one-from-each-of-(L,R,O) at all non-root internal nodes
//  partitions all rooted triplets exactly once.  The root has O = empty and no
//  tCF annotation.
//
//  Gene-flow direction (rooted polarization):
//    Under MSC (and symmetric JC69) the two discordant rates satisfy
//    E[tCF2] = E[tCF3].  A significant signed excess
//        delta = tCF2 - tCF3,   Z = (N2 - N3) / sqrt(N2 + N3)
//    is polarized by the outgroup O:
//        delta > 0 (tCF2 excess, (L,O)|R)  -> flow between L and O
//        delta < 0 (tCF3 excess, (R,O)|L)  -> flow between R and O
//    This is the rooted-triplet analog of the ABBA-BABA / D3 asymmetry.
//
//  Output helpers:
//    treeToNewickTCF / treeToNexusTCF
//        NEXUS tree with [&tCF1=...,tCF2=...,tCF3=...,...] node comments.
//    treeToNewickBlob / treeToNexusBlob
//        ASTRAL-style blob/polytomy version: contract the branch above v when
//        tCF1 < minTCF1, or (optionally) when the tCF2/tCF3 asymmetry is
//        significant (|Z| > asymZ).  Contracted nodes are written as
//        multifurcations ("blobs").
// =============================================================================

#include "data.hpp"

#include <cmath>
#include <cctype>
#include <functional>
#include <iomanip>
#include <sstream>

namespace wtriper {

static inline std::string const TCF1 = "tCF1";
static inline std::string const TCF2 = "tCF2";
static inline std::string const TCF3 = "tCF3";
static inline std::string const TCF_TOTAL = "tCF_total";
static inline std::string const TCF_DELTA = "tCF_delta";
static inline std::string const TCF_Z = "tCF_z";
static inline std::string const GF_DIR = "GF_dir";

struct TripletCFEntry {
	double n1 = 0.0; // (L,R)|O votes (weighted)
	double n2 = 0.0; // (L,O)|R
	double n3 = 0.0; // (R,O)|L
	double d2 = 0.0; // sum_sites (n2_site - n3_site)^2  (site-level variance proxy)
	double total() const noexcept { return n1 + n2 + n3; }
	double tCF1() const noexcept { double t = total(); return t > 0 ? n1 / t : 0.0; }
	double tCF2() const noexcept { double t = total(); return t > 0 ? n2 / t : 0.0; }
	double tCF3() const noexcept { double t = total(); return t > 0 ? n3 / t : 0.0; }
	double delta() const noexcept { double t = total(); return t > 0 ? (n2 - n3) / t : 0.0; }
	double asymZ() const noexcept {
		// site-level variance proxy: accounts for within-site correlation of
		// the many taxon combinations sharing one column (i.i.d. sites).
		return d2 > 0 ? (n2 - n3) / std::sqrt(d2) : 0.0;
	}
};

struct TripletCFResult {
	vector<TripletCFEntry> byNode; // indexed in detail::preorder(tree)
};

// One postorder DP pass per site; fills tCF1/2/3 node attributes.
template<class DataClass>
TripletCFResult computeTripletCF(common::AnnotatedBinaryTree& tree,
                                 DataClass const& data,
                                 bool useSiteWeights = true) {
	using Tree = common::AnnotatedBinaryTree;
	vector<Tree::Node*> nodes = detail::preorder(tree);
	size_t nNodes = nodes.size();
	TripletCFResult res;
	res.byNode.assign(nNodes, TripletCFEntry{});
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
	Tree::Node* rootNode = tree.root();
	size_t rootId = nodeId.at(rootNode);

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
					sub[i] = { (long long)c[0], (long long)c[1],
					           (long long)c[2], (long long)c[3] };
				}
			}

			for (size_t ii = nNodes; ii-- > 0; ) {
				if (isLeaf[ii]) continue;
				for (int k = 0; k < 4; ++k) sub[ii][k] = sub[lc[ii]][k] + sub[rc[ii]][k];
			}

			double sw = useSiteWeights ? data.siteWeight(e.iGenomePosBegin + (index_t)j) : 1.0;
			auto const& T = sub[rootId];

			for (size_t ii = 0; ii < nNodes; ++ii) {
				if (isLeaf[ii] || ii == rootId) continue;
				auto const& A = sub[lc[ii]];
				auto const& B = sub[rc[ii]];
				long long sA = A[0] + A[1] + A[2] + A[3];
				long long sB = B[0] + B[1] + B[2] + B[3];
				long long sV = sub[ii][0] + sub[ii][1] + sub[ii][2] + sub[ii][3];
				long long sT = T[0] + T[1] + T[2] + T[3];
				long long sC = sT - sV; // outside size (number of observed samples)
				double n1 = 0.0, n2 = 0.0, n3 = 0.0;
				for (int s = 0; s < 4; ++s) {
					long long Cs = T[s] - sub[ii][s];
					if (Cs < 0) Cs = 0;
					n1 += (double)A[s] * (double)B[s] * (double)(sC - Cs);
					n2 += (double)A[s] * (double)Cs * (double)(sB - B[s]);
					n3 += (double)B[s] * (double)Cs * (double)(sA - A[s]);
				}
				res.byNode[ii].n1 += sw * n1;
				res.byNode[ii].n2 += sw * n2;
				res.byNode[ii].n3 += sw * n3;
				double ds = sw * (n2 - n3);
				res.byNode[ii].d2 += ds * ds;
			}
		}
	}

	// annotate tree nodes (non-root internal nodes with informative data)
	for (size_t i = 0; i < nNodes; ++i) {
		if (isLeaf[i] || i == rootId) continue;
		Tree::Node* nd = nodes[i];
		auto const& e = res.byNode[i];
		if (e.total() <= 0.0) continue;
		nd->set<double>(TCF1, e.tCF1());
		nd->set<double>(TCF2, e.tCF2());
		nd->set<double>(TCF3, e.tCF3());
		nd->set<double>(TCF_TOTAL, e.total());
		nd->set<double>(TCF_DELTA, e.delta());
		nd->set<double>(TCF_Z, e.asymZ());
		// directional label: "L-O" if tCF2 excess, "R-O" if tCF3 excess
		double z = e.asymZ();
		std::string dir = (z > 0 ? "L-O" : (z < 0 ? "R-O" : "none"));
		nd->set<std::string>(GF_DIR, dir);
	}
	return res;
}

// -----------------------------------------------------------------------------
//  Newick / NEXUS writers
// -----------------------------------------------------------------------------

namespace detail {

using Node = common::AnnotatedBinaryTree::Node;

inline std::string nexusLabel(size_t iTaxon) {
	std::string name = common::taxonName2ID[iTaxon];
	bool quote = false;
	for (char c : name) {
		if (std::isspace((unsigned char)c) || c == '(' || c == ')' || c == ',' ||
		    c == ':' || c == ';' || c == '[' || c == ']' || c == '\'') {
			quote = true; break;
		}
	}
	if (!quote) return name;
	std::string out = "'";
	for (char c : name) {
		if (c == '\'') out += "''";
		else out += c;
	}
	out += "'";
	return out;
}

inline std::string fmtCF(double v, int prec = 6) {
	std::ostringstream os;
	os << std::fixed << std::setprecision(prec) << v;
	return os.str();
}

struct TCFWriteOptions {
	bool withFlow = false;    // include delta, z, flow direction in comments
	bool withTotal = false;   // include raw weighted total informative votes
	double flowZ = 1.96;      // |Z| threshold to call a flow direction
	double flowDelta = 0.01;  // minimum |tCF2 - tCF3| effect size
	int precision = 6;
};

inline void writeNewickTCFNode(Node* nd, Node* root,
                               TCFWriteOptions const& opt, std::ostream& os) {
	if (nd->isLeaf()) {
		os << nexusLabel(nd->get<size_t>(common::AnnotatedBinaryTree::LEAF_ID));
		return;
	}
	os << "(";
	writeNewickTCFNode(nd->leftChild(), root, opt, os);
	os << ",";
	writeNewickTCFNode(nd->rightChild(), root, opt, os);
	os << ")";
	if (nd != root && nd->has<double>(TCF1)) {
		double c1 = nd->get<double>(TCF1);
		double c2 = nd->get<double>(TCF2);
		double c3 = nd->get<double>(TCF3);
		os << "[&tCF1=" << fmtCF(c1, opt.precision)
		   << ",tCF2=" << fmtCF(c2, opt.precision)
		   << ",tCF3=" << fmtCF(c3, opt.precision);
		if (opt.withTotal && nd->has<double>(TCF_TOTAL))
			os << ",tCF_total=" << fmtCF(nd->get<double>(TCF_TOTAL), 6);
		if (opt.withFlow && nd->has<double>(TCF_DELTA)) {
			double z = nd->get<double>(TCF_Z);
			double d = nd->get<double>(TCF_DELTA);
			std::string call = (z > opt.flowZ && d > opt.flowDelta) ? "L-O"
			                 : (z < -opt.flowZ && d < -opt.flowDelta) ? "R-O" : "none";
			os << ",delta=" << fmtCF(d, opt.precision)
			   << ",z=" << fmtCF(z, 3)
			   << ",flow=" << call;
		}
		os << "]";
	}
}

} // namespace detail

inline std::string treeToNewickTCF(common::AnnotatedBinaryTree const& tree,
                                   detail::TCFWriteOptions const& opt = {}) {
	std::ostringstream os;
	if (!tree.empty()) detail::writeNewickTCFNode(tree.root(), tree.root(), opt, os);
	os << ";";
	return os.str();
}

inline std::string treeToNexusTCF(common::AnnotatedBinaryTree const& tree,
                                  std::string const& treeName = "species_tree",
                                  detail::TCFWriteOptions const& opt = {}) {
	std::ostringstream os;
	os << "#NEXUS\nBEGIN TREES;\n  TREE " << treeName << " = [&R] "
	   << treeToNewickTCF(tree, opt) << "\nEND;\n";
	return os.str();
}

// -----------------------------------------------------------------------------
//  Blob / polytomy writer (ASTRAL-style contraction of tCF-deviating branches)
//
//  Contract the branch above an internal non-root node v when:
//      tCF1(v) < minTCF1
//   or (contractAsymmetric && |Z(v)| > asymZ)
//  i.e. either the node is not majority-supported (standard ASTRAL-like
//  polytomy) or its tCF2/tCF3 asymmetry is significant (gene-flow-like signal).
//  Contracted nodes are flattened into their parent, producing multifurcations.
// -----------------------------------------------------------------------------

struct BlobOptions {
	double minTCF1 = 0.5;          // contract if tCF1 < this
	double asymZ = 1.96;           // |Z| threshold for asymmetry contraction
	double minAsymDelta = 0.02;    // minimum |tCF2 - tCF3| effect size for contraction
	bool contractAsymmetric = true;
	bool annotate = true;          // annotate remaining resolved nodes with tCF
	bool withFlow = false;
	int precision = 6;
};

namespace detail {

inline bool isBlobNode(Node* nd, BlobOptions const& opt) {
	if (nd->isLeaf() || !nd->has<double>(TCF1)) return false;
	if (nd->get<double>(TCF1) < opt.minTCF1) return true;
	if (opt.contractAsymmetric && nd->has<double>(TCF_Z)) {
		if (std::fabs(nd->get<double>(TCF_DELTA)) > opt.minAsymDelta &&
		    std::fabs(nd->get<double>(TCF_Z)) > opt.asymZ) return true;
	}
	return false;
}

inline void collectBlobChildren(Node* nd, BlobOptions const& opt, vector<Node*>& out) {
	if (nd->isLeaf()) { out.push_back(nd); return; }
	if (isBlobNode(nd, opt)) {
		collectBlobChildren(nd->leftChild(), opt, out);
		collectBlobChildren(nd->rightChild(), opt, out);
	}
	else out.push_back(nd);
}

inline void writeBlobNode(Node* nd, Node* root,
                          BlobOptions const& opt, std::ostream& os) {
	if (nd->isLeaf()) {
		os << nexusLabel(nd->get<size_t>(common::AnnotatedBinaryTree::LEAF_ID));
		return;
	}
	vector<Node*> ch;
	collectBlobChildren(nd->leftChild(), opt, ch);
	collectBlobChildren(nd->rightChild(), opt, ch);
	os << "(";
	for (size_t i = 0; i < ch.size(); ++i) {
		if (i) os << ",";
		writeBlobNode(ch[i], root, opt, os);
	}
	os << ")";
	if (opt.annotate && nd != root && nd->has<double>(TCF1)) {
		double c1 = nd->get<double>(TCF1), c2 = nd->get<double>(TCF2), c3 = nd->get<double>(TCF3);
		os << "[&tCF1=" << fmtCF(c1, opt.precision)
		   << ",tCF2=" << fmtCF(c2, opt.precision)
		   << ",tCF3=" << fmtCF(c3, opt.precision);
		if (opt.withFlow && nd->has<double>(TCF_DELTA)) {
			double z = nd->get<double>(TCF_Z);
			double d = nd->get<double>(TCF_DELTA);
			std::string call = (z > 1.96 && d > 0.01) ? "L-O"
			                 : (z < -1.96 && d < -0.01) ? "R-O" : "none";
			os << ",delta=" << fmtCF(d, opt.precision)
			   << ",z=" << fmtCF(z, 3) << ",flow=" << call;
		}
		os << "]";
	}
}

} // namespace detail

inline std::string treeToNewickBlob(common::AnnotatedBinaryTree const& tree,
                                    BlobOptions const& opt = {}) {
	std::ostringstream os;
	if (!tree.empty()) detail::writeBlobNode(tree.root(), tree.root(), opt, os);
	os << ";";
	return os.str();
}

inline std::string treeToNexusBlob(common::AnnotatedBinaryTree const& tree,
                                   std::string const& treeName = "species_tree_blob",
                                   BlobOptions const& opt = {}) {
	std::ostringstream os;
	os << "#NEXUS\nBEGIN TREES;\n  TREE " << treeName << " = [&R] "
	   << treeToNewickBlob(tree, opt) << "\nEND;\n";
	return os.str();
}

} // namespace wtriper

#endif // WTRIPER_TCF_HPP
