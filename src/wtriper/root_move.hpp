#ifndef WTRIPER_ROOT_MOVE_HPP
#define WTRIPER_ROOT_MOVE_HPP

// =============================================================================
//  Extended root-reset operator: Big Pulley with geometric decay
//
//  Representation: common::AnnotatedBinaryTree is a rooted binary tree; its
//  degree-2 root node corresponds to the root placed on one edge of the
//  unrooted tree.  Suppressing the root node and joining its two children
//  gives the unrooted tree with 2n-3 edges = 2n-3 candidate root positions.
//
//  UnrootedView:
//    - from(tree)        : build the suppressed unrooted adjacency
//    - rerootAtEdge(u,v) : rebuild a rooted binary tree with the root on u-v
//    - rootEdgeDistance(): BFS distance from the current root edge
//
//  BigPulleyMove:
//    pick a new root edge e != current root edge with probability proportional
//    to lambda^{d(e)}, where d(e) = max(dist[u], dist[v]) is the edge distance
//    from the current root edge (line-graph distance) and lambda < 1/2 keeps
//    the normalizer bounded on balanced trees (the "gentle" root move).
//    Skipping the current root edge avoids a self-loop with weight 1 (which
//    otherwise has probability >= 1/3 for lambda = 0.25); all candidates then
//    have d >= 1.  The unrooted topology is unchanged; only the root moves.
//
//  NOTE for MCMC: this proposal is not symmetric because the normalizer
//  Z_T = sum_{f != e} lambda^{d_T(e,f)} depends on the current root edge;
//  a Metropolis-Hastings acceptance ratio must include Z_T / Z_T' (or use a
//  symmetric proposal).  Hill climbing / annealing does not need this factor.
// =============================================================================

#include "common.hpp"
#include <queue>

namespace wtriper {

class UnrootedView {
public:
	struct Vertex {
		int taxon = -1;   // >= 0 for a leaf, -1 for an internal vertex
		vector<int> adj;
	};

	vector<Vertex> v;
	int rootU = -1, rootV = -1; // endpoints of the current root edge

	static UnrootedView from(common::AnnotatedBinaryTree const& tree) {
		using Tree = common::AnnotatedBinaryTree;
		UnrootedView g;
		Tree::Node* root = tree.root();
		if (!root) return g;

		vector<Tree::Node*> nodes = detail::preorder(tree);
		std::unordered_map<Tree::Node*, int> id;
		id.reserve(nodes.size() * 2);
		for (Tree::Node* nd : nodes) {
			if (nd == root) continue;
			int idx = (int)g.v.size();
			id[nd] = idx;
			Vertex vv;
			if (nd->isLeaf()) vv.taxon = (int)nd->get<size_t>(Tree::LEAF_ID);
			g.v.push_back(std::move(vv));
		}

		auto addEdge = [&](int a, int b) {
			g.v[(size_t)a].adj.push_back(b);
			g.v[(size_t)b].adj.push_back(a);
		};

		// Suppress the old root: join its two children by the root edge.
		int a = id.at(root->leftChild());
		int b = id.at(root->rightChild());
		addEdge(a, b);
		g.rootU = a;
		g.rootV = b;

		// Every other parent-child edge (parent != old root).
		for (Tree::Node* nd : nodes) {
			if (nd == root || nd->isLeaf()) continue;
			int u = id.at(nd);
			addEdge(u, id.at(nd->leftChild()));
			addEdge(u, id.at(nd->rightChild()));
		}
		return g;
	}

	// Build the rooted binary subtree on the component of `a` after removing
	// edge (a,b).  Internal vertices have degree 3 -> exactly two remaining
	// neighbours; leaves have none.
	common::AnnotatedBinaryTree buildComponent(int a, int b) const {
		using Tree = common::AnnotatedBinaryTree;
		vector<int> nb;
		for (int w : v[(size_t)a].adj) if (w != b) nb.push_back(w);
		if (nb.empty()) {
			Tree t;
			t.emplaceRoot(Tree::LEAF_ID, (size_t)v[(size_t)a].taxon);
			return t;
		}
		Tree left = buildComponent(nb[0], a);
		Tree right = buildComponent(nb[1], a);
		left.regraftRoot(right); // new root: left child = old left, right = right
		return left;
	}

	// Re-root on edge (u, v); the unrooted topology is unchanged.
	common::AnnotatedBinaryTree rerootAtEdge(int u, int vtx) const {
		common::AnnotatedBinaryTree t = buildComponent(u, vtx);
		common::AnnotatedBinaryTree r = buildComponent(vtx, u);
		t.regraftRoot(r);
		return t;
	}

	// BFS distances (in edges) from the two endpoints of the current root edge.
	vector<int> rootEdgeDistance() const {
		vector<int> dist(v.size(), -1);
		std::queue<int> q;
		if (rootU >= 0) { dist[(size_t)rootU] = 0; q.push(rootU); }
		if (rootV >= 0 && dist[(size_t)rootV] < 0) { dist[(size_t)rootV] = 0; q.push(rootV); }
		while (!q.empty()) {
			int x = q.front();
			q.pop();
			for (int y : v[(size_t)x].adj) {
				if (dist[(size_t)y] < 0) {
					dist[(size_t)y] = dist[(size_t)x] + 1;
					q.push(y);
				}
			}
		}
		return dist;
	}
};

struct BigPulleyMove {
	double lambda = 0.25; // geometric decay; keep < 0.5

	// Propose a new rooted tree by moving the root to a new edge with
	// probability proportional to lambda^{d(edge)}.
	template<typename Random>
	common::AnnotatedBinaryTree propose(common::AnnotatedBinaryTree const& tree,
	                                    Random& rng) const {
		UnrootedView g = UnrootedView::from(tree);
		vector<int> dist = g.rootEdgeDistance();

		struct Edge { int u, v; double w; };
		vector<Edge> edges;
		double Z = 0.0;
		for (int u = 0; u < (int)g.v.size(); ++u) {
			for (int w : g.v[(size_t)u].adj) {
				if (u < w) {
					// Skip the current root edge: d = 0 there and lambda^0 = 1
					// would create a large self-loop probability.
					bool isCurrent = (u == g.rootU && w == g.rootV) ||
					                 (u == g.rootV && w == g.rootU);
					if (isCurrent) continue;
					int d = std::max(dist[(size_t)u], dist[(size_t)w]);
					double wt = std::pow(lambda, (double)d);
					edges.push_back({ u, w, wt });
					Z += wt;
				}
			}
		}

		int chosenU = g.rootU, chosenV = g.rootV;
		if (Z > 0.0) {
			std::uniform_real_distribution<double> U(0.0, 1.0);
			double r = U(rng.generator) * Z;
			for (auto const& e : edges) {
				r -= e.w;
				if (r <= 0.0) { chosenU = e.u; chosenV = e.v; break; }
			}
		}
		return g.rerootAtEdge(chosenU, chosenV);
	}
};

} // namespace wtriper

#endif // WTRIPER_ROOT_MOVE_HPP
