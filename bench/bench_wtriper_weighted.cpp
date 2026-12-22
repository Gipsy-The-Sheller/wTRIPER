// wTRIPER benchmark driver (experimental):
//   read alignment -> pre-count rooted-triplet votes (OpenMP-accelerated if
//   built with -fopenmp) -> symmetric Z^2 triplet multipliers
//   -> multi-start weighted greedy rooted-triplet insertion (using pre-counted
//      triplets directly, O(n^4) per start for n taxa) -> optional weighted
//      root-position refinement -> Newick output.
//
// Contrast with bench_wtriper.cpp (TRIPER, unweighted, stepwise color scoring).
//
// usage: bench_wtriper_weighted <alignment> [-t threads] [-r starts]
//                               [--seed S] [--chunk N] [--time] [--no-root-refine]

#include "wtriper/wtriper.hpp"

#include <chrono>
#include <iostream>
#include <cstring>
#include <random>
#ifdef _OPENMP
#include <omp.h>
#endif

using std::size_t;
using Clock = std::chrono::steady_clock;
static double secs(Clock::time_point a, Clock::time_point b) {
	return std::chrono::duration<double>(b - a).count();
}

namespace {

using Tree = common::AnnotatedBinaryTree;

// Weighted greedy insertion for one taxon order.
// For a candidate sister node s, inserting the new taxon x as sister to
// subtree(s) determines the rooted topology of every triple {x,a,b}:
//   a,b in S        -> (a,b)|x
//   a in S, b out   -> (x,a)|b
//   a out, b in S   -> (x,b)|a
//   both out        -> compare old LCA depths of (x,a),(x,b),(a,b); deepest pair is cherry.
// Sum over all old pairs of w_{xab} * votes(displayed topology); choose s maximizing it.
Tree greedyOrderTree(std::vector<size_t> const& order,
                     size_t nTaxa,
                     wtriper::PrecountedTriplets const& pt,
                     wtriper::TripletWeights const& tw,
                     double& outScore) {
	Tree tree;
	tree.emplaceRoot(Tree::LEAF_ID, order[0]);
	tree.emplaceRoot(Tree::LEAF_ID, order[1]);
	std::vector<size_t> present;
	present.push_back(order[0]);
	present.push_back(order[1]);
	double score = 0.0;

	for (size_t ins = 2; ins < order.size(); ++ins) {
		size_t x = order[ins];
		std::vector<Tree::Node*> nodes = wtriper::detail::preorder(tree);
		size_t m = nodes.size();
		std::unordered_map<Tree::Node*, size_t> id;
		id.reserve(m * 2);
		for (size_t i = 0; i < m; ++i) id[nodes[i]] = i;

		std::vector<size_t> par(m, (size_t)-1), depth(m, 0), lc(m, (size_t)-1), rc(m, (size_t)-1);
		std::vector<bool> isLeaf(m, false);
		std::vector<size_t> leafTaxon(m, (size_t)-1);
		for (size_t i = 0; i < m; ++i) {
			Tree::Node* nd = nodes[i];
			if (nd->isLeaf()) {
				isLeaf[i] = true;
				leafTaxon[i] = nd->get<size_t>(Tree::LEAF_ID);
			}
			else {
				lc[i] = id.at(nd->leftChild());
				rc[i] = id.at(nd->rightChild());
			}
			if (i > 0) { // preorder: parent precedes children
				par[i] = id.at(nd->parent());
				depth[i] = depth[par[i]] + 1;
			}
		}

		// subtree membership over all taxa
		std::vector<std::vector<unsigned char> > mem(m, std::vector<unsigned char>(nTaxa, 0));
		for (size_t ii = m; ii-- > 0; ) {
			if (isLeaf[ii]) {
				if (leafTaxon[ii] < nTaxa) mem[ii][leafTaxon[ii]] = 1;
			}
			else {
				for (size_t t = 0; t < nTaxa; ++t)
					mem[ii][t] = (unsigned char)(mem[lc[ii]][t] | mem[rc[ii]][t]);
			}
		}

		std::vector<size_t> taxonNode(nTaxa, (size_t)-1);
		for (size_t i = 0; i < m; ++i)
			if (isLeaf[i] && leafTaxon[i] < nTaxa) taxonNode[leafTaxon[i]] = i;

		// lcaDepth[i][t] = depth of LCA(node i, leaf taxon t)
		std::vector<std::vector<int> > lcaDepth(m, std::vector<int>(nTaxa, 0));
		for (size_t i = 0; i < m; ++i) {
			for (size_t t : present) {
				if (mem[i][t]) {
					lcaDepth[i][t] = (int)depth[i];
				}
				else {
					size_t p = par[i];
					while (p != (size_t)-1 && !mem[p][t]) p = par[p];
					lcaDepth[i][t] = (p == (size_t)-1) ? -1 : (int)depth[p];
				}
			}
		}

		double bestDelta = -1e300;
		size_t bestNode = 0;
		size_t k = present.size();
		for (size_t s = 0; s < m; ++s) {
			double delta = 0.0;
			for (size_t ai = 0; ai < k; ++ai) {
				size_t a = present[ai];
				unsigned char ia = mem[s][a];
				for (size_t bi = ai + 1; bi < k; ++bi) {
					size_t b = present[bi];
					unsigned char ib = mem[s][b];
					double w = tw(x, a, b);
					if (w == 0.0) continue;
					double v;
					if (ia && ib) {
						v = wtriper::voteForPair(pt, a, b, x);
					}
					else if (ia && !ib) {
						v = wtriper::voteForPair(pt, x, a, b);
					}
					else if (!ia && ib) {
						v = wtriper::voteForPair(pt, x, b, a);
					}
					else {
						int d_xa = lcaDepth[s][a];
						int d_xb = lcaDepth[s][b];
						int d_ab = lcaDepth[taxonNode[a]][b];
						if (d_ab >= d_xa && d_ab >= d_xb)
							v = wtriper::voteForPair(pt, a, b, x);
						else if (d_xa >= d_xb)
							v = wtriper::voteForPair(pt, x, a, b);
						else
							v = wtriper::voteForPair(pt, x, b, a);
					}
					delta += w * v;
				}
			}
			if (delta > bestDelta) { bestDelta = delta; bestNode = s; }
		}

		nodes[bestNode]->emplaceAbove(Tree::LEAF_ID, x);
		score += bestDelta;
		present.push_back(x);
	}
	outScore = score;
	return tree;
}

} // namespace

int main(int argc, char* argv[]) {
	if (argc < 2) { std::cerr << "usage: bench_wtriper_weighted <alignment> ...\n"; return 1; }
	std::string file = argv[1];
	size_t nThreads = 1, nStarts = 8, chunkSize = 10000;
	uint64_t seed = 20261222ULL;
	bool rootRefine = true, printTime = false;
	for (int i = 2; i < argc; ++i) {
		if (!std::strcmp(argv[i], "-t") && i + 1 < argc) nThreads = std::stoull(argv[++i]);
		else if (!std::strcmp(argv[i], "-r") && i + 1 < argc) nStarts = std::stoull(argv[++i]);
		else if (!std::strcmp(argv[i], "--seed") && i + 1 < argc) seed = std::stoull(argv[++i]);
		else if (!std::strcmp(argv[i], "--chunk") && i + 1 < argc) chunkSize = std::stoull(argv[++i]);
		else if (!std::strcmp(argv[i], "--no-root-refine")) rootRefine = false;
		else if (!std::strcmp(argv[i], "--time")) printTime = true;
	}
#ifdef _OPENMP
	if (nThreads > 1) omp_set_num_threads((int)nThreads);
#endif

	using Attrs = wtriper::DefaultColorAttributes;
	using Color = wtriper::TripletColor<Attrs>;
	using Data = Color::SharedConstData;

	auto T0 = Clock::now();
	Data data = wtriper::readAlignment<Data>(file, chunkSize);
	auto T1 = Clock::now();
	size_t nTaxa = data.nTaxa();
	if (nTaxa < 3 || data.nGenomePos == 0) return 2;

	auto pt = wtriper::buildPrecountedTriplets<Data>(data);
	auto T2 = Clock::now();
	auto tw = wtriper::tripletWeightsFromPrecounted(pt);
	auto T3 = Clock::now();

	std::mt19937_64 rng(seed);
	std::vector<size_t> baseOrder(nTaxa);
	for (size_t i = 0; i < nTaxa; ++i) baseOrder[i] = i;

	Tree best;
	double bestScore = -1e300;
	for (size_t s = 0; s < nStarts; ++s) {
		std::shuffle(baseOrder.begin(), baseOrder.end(), rng);
		double sc = 0.0;
		Tree tr = greedyOrderTree(baseOrder, nTaxa, pt, tw, sc);
		if (sc > bestScore) { bestScore = sc; best = std::move(tr); }
	}
	auto T4 = Clock::now();
	{
		double chk = wtriper::treeScoreFromPrecounted<Tree, wtriper::TripletWeights>(best, pt, &tw);
		if (std::fabs(chk - bestScore) > 1e-6 * std::max(1.0, std::fabs(chk))) {
			std::cerr << "[WARN] greedy incremental score mismatch: " << bestScore << " vs " << chk << "\n";
		}
	}

	if (rootRefine) {
		auto g = wtriper::UnrootedView::from(best);
		double bestRScore = wtriper::treeScoreFromPrecounted<Tree, wtriper::TripletWeights>(best, pt, &tw);
		Tree bestRoot = std::move(best);
		for (int u = 0; u < (int)g.v.size(); ++u) {
			for (int v : g.v[(size_t)u].adj) if (u < v) {
				Tree cand = g.rerootAtEdge(u, v);
				double sc = wtriper::treeScoreFromPrecounted<Tree, wtriper::TripletWeights>(cand, pt, &tw);
				if (sc > bestRScore) { bestRScore = sc; bestRoot = std::move(cand); }
			}
		}
		best = std::move(bestRoot);
		bestScore = bestRScore;
	}
	auto T5 = Clock::now();

	if (printTime) {
		std::cerr << "[time] read=" << secs(T0, T1)
		          << " precount=" << secs(T1, T2)
		          << " weights=" << secs(T2, T3)
		          << " greedy=" << secs(T3, T4)
		          << " rootRefine=" << secs(T4, T5)
		          << " total=" << secs(T0, T5)
		          << " score=" << bestScore << "\n";
	}
	best.displaySimpleNewick(std::cout);
	std::cout << "\n";
	return 0;
}
