#ifndef WTRIPER_EIGEN_SU_HPP
#define WTRIPER_EIGEN_SU_HPP

// =============================================================================
//  Species-tree SU branch lengths from eigenfunction pair correlations
//
//  For a reversible model with orthonormal eigenfunctions psi_r and decay
//  rates lambda_r, two leaves i,j in a star tree satisfy
//      E[ psi_r(X_i) psi_r(X_j) ] = exp(-lambda_r (l_i + l_j)).
//  For a local tripartition (A,B | C) around an internal edge, the MSC
//  average under a strict clock is
//      X_r^{AB} = exp(-2 lambda_r s)     / (1 + 2 lambda_r / lambda_2),
//      X_r^{AC} = exp(-2 lambda_r(s+D))  / (1 + 2 lambda_r / lambda_2),
//  hence  D = log(X_r^{AB} / X_r^{AC}) / (2 lambda_r).
//
//  This header implements this psi-correlation estimator for T92 and F84
//  (and recovers the JC69 Fourier SU estimate when pi=(1/4,...), kappa=0).
// =============================================================================

#include "data.hpp"
#include "submodel.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <unordered_map>

namespace wtriper {

struct EigenSUEntry {
	// pairCorr[mode][0=AB, 1=AC, 2=BC], summed over sites (weights cancel in ratio)
	std::array<std::array<double, 3>, 3> pairSum{};
	std::array<double, 3> deltaByMode{
		std::numeric_limits<double>::quiet_NaN(),
		std::numeric_limits<double>::quiet_NaN(),
		std::numeric_limits<double>::quiet_NaN()};
	double deltaU = std::numeric_limits<double>::quiet_NaN();
	double deltaV = std::numeric_limits<double>::quiet_NaN();
	double delta = std::numeric_limits<double>::quiet_NaN();
	bool valid = false;
};

struct EigenSUResult {
	vector<EigenSUEntry> byNode; // indexed in detail::preorder(tree)
	size_t nValid = 0;
	SpectralDNAModel model;
};

// Compute per-node eigenfunction pair correlations and SU branch lengths.
// Only non-root internal nodes with a sibling tripartition receive an entry.
template<class DataClass>
EigenSUResult computeLocalEigenSULengths(common::AnnotatedBinaryTree& tree,
                                         DataClass const& data,
                                         SpectralDNAModel const& model,
                                         bool useSiteWeights = true) {
	using Tree = common::AnnotatedBinaryTree;
	vector<Tree::Node*> nodes = detail::preorder(tree);
	const size_t nNodes = nodes.size();

	EigenSUResult res;
	res.model = model;
	res.byNode.assign(nNodes, EigenSUEntry{});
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
	const size_t rootId = nodeId.at(rootNode);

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
					sub[i] = { (long long)c[0], (long long)c[1],
					           (long long)c[2], (long long)c[3] };
				}
			}
			for (size_t ii = nNodes; ii-- > 0; ) {
				if (isLeaf[ii]) continue;
				for (int k = 0; k < 4; ++k)
					sub[ii][k] = sub[lc[ii]][k] + sub[rc[ii]][k];
			}
			const double sw = useSiteWeights
				? data.siteWeight(e.iGenomePosBegin + (index_t)j) : 1.0;
			if (sw == 0.0) continue;

			for (size_t ii = 0; ii < nNodes; ++ii) {
				if (isLeaf[ii] || ii == rootId || sib[ii] == (size_t)-1) continue;
				auto const& A = sub[lc[ii]];
				auto const& B = sub[rc[ii]];
				auto const& C = sub[sib[ii]];
				long long sA = A[0] + A[1] + A[2] + A[3];
				long long sB = B[0] + B[1] + B[2] + B[3];
				long long sC = C[0] + C[1] + C[2] + C[3];
				if (sA <= 0 || sB <= 0 || sC <= 0) continue;

				for (int r = 0; r < 3; ++r) {
					double ma = 0.0, mb = 0.0, mc = 0.0;
					for (int k = 0; k < 4; ++k) {
						ma += (double)A[k] * model.psi[r][k];
						mb += (double)B[k] * model.psi[r][k];
						mc += (double)C[k] * model.psi[r][k];
					}
					ma /= (double)sA;
					mb /= (double)sB;
					mc /= (double)sC;
					auto& ps = res.byNode[ii].pairSum[r];
					ps[0] += sw * ma * mb; // AB (two children of v)
					ps[1] += sw * ma * mc; // AC (cross)
					ps[2] += sw * mb * mc; // BC (cross)
				}
			}
		}
	}

	const double tiny = std::numeric_limits<double>::min();
	for (size_t i = 0; i < nNodes; ++i) {
		auto& e = res.byNode[i];
		bool any = false;
		for (int r = 0; r < 3; ++r) {
			const double xAB = e.pairSum[r][0];
			const double xAC = e.pairSum[r][1];
			if (xAB > tiny && xAC > tiny && model.lambda[r] > 0.0) {
				e.deltaByMode[r] = std::log(xAB / xAC) / (2.0 * model.lambda[r]);
				any = true;
			}
		}
		if (!any) continue;
		e.valid = true;
		++res.nValid;

		const double d0 = e.deltaByMode[0];
		const double d1 = e.deltaByMode[1];
		const double d2 = e.deltaByMode[2];
		e.deltaU = d0;

		// Modes 2 and 3 share the rate v and are supported on disjoint base
		// classes (purine vs pyrimidine); average whichever are finite.
		bool v1 = std::isfinite(d1), v2 = std::isfinite(d2);
		if (v1 && v2) e.deltaV = 0.5 * (d1 + d2);
		else if (v1) e.deltaV = d1;
		else if (v2) e.deltaV = d2;

		// Simple combined diagnostic; for variance-weighted GMM use the three
		// per-mode estimates directly.
		if (std::isfinite(e.deltaU) && std::isfinite(e.deltaV))
			e.delta = 0.5 * (e.deltaU + e.deltaV);
		else if (std::isfinite(e.deltaU)) e.delta = e.deltaU;
		else e.delta = e.deltaV;
	}
	return res;
}

// Optional node attributes for inspection/writers.
inline void annotateEigenSULengths(common::AnnotatedBinaryTree& tree,
                                   EigenSUResult const& res) {
	using Tree = common::AnnotatedBinaryTree;
	vector<Tree::Node*> nodes = detail::preorder(tree);
	for (size_t i = 0; i < nodes.size() && i < res.byNode.size(); ++i) {
		auto const& e = res.byNode[i];
		if (!e.valid) continue;
		Tree::Node* nd = nodes[i];
		if (std::isfinite(e.delta)) nd->set<double>("EIG_SU", e.delta);
		if (std::isfinite(e.deltaU)) nd->set<double>("EIG_SU_u", e.deltaU);
		if (std::isfinite(e.deltaV)) nd->set<double>("EIG_SU_v", e.deltaV);
		for (int r = 0; r < 3; ++r)
			if (std::isfinite(e.deltaByMode[r]))
				nd->set<double>("EIG_SU_mode" + std::to_string(r + 1),
				                e.deltaByMode[r]);
	}
}

} // namespace wtriper

#endif // WTRIPER_EIGEN_SU_HPP
