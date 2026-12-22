// Minimal wTRIPER benchmark driver (draft):
//   read alignment -> multi-start random-order rooted placement
//   -> optional exhaustive root-position refinement via pre-counted triplets
//   -> output Newick.
//
// usage: bench_wtriper <alignment> [-t threads] [-r starts] [--seed S]
//                       [--chunk N] [--no-root-refine] [--time]

#include "wtriper/wtriper.hpp"
#include "placement_algorithm.hpp"

#include <chrono>
#include <iostream>
#include <cstring>

using std::size_t;
using Clock = std::chrono::steady_clock;
static double secs(Clock::time_point a, Clock::time_point b) {
	return std::chrono::duration<double>(b - a).count();
}

struct BenchAttrs {
	using score_t = double;
	using cnt_taxon_t = unsigned char;
	using cnt_t = unsigned char;
	using cnt4_t = unsigned int;
	using index_t = long long;
	static inline score_t constexpr ZERO = 0;
	static inline score_t constexpr EPSILON = 1e-3;
};

int main(int argc, char* argv[]) {
	if (argc < 2) { std::cerr << "usage: bench_wtriper <alignment> ...\n"; return 1; }
	std::string file = argv[1];
	size_t nThreads = 1, nStarts = 1, chunkSize = 10000;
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

	using Attrs = BenchAttrs;
	using Color = wtriper::TripletColor<Attrs>;
	using Data = Color::SharedConstData;
	using Tree = common::AnnotatedBinaryTree;

	auto T0 = Clock::now();
	Data data = wtriper::readAlignment<Data>(file, chunkSize);
	auto T1 = Clock::now();
	if (data.nTaxa() < 3 || data.nGenomePos == 0) return 2;

	Color color(data);
	thread_pool::ThreadPool<double, thread_pool::SimpleScheduler> tp(nThreads, 0, data.nElements());
	using Placement = placement_algorithm::StepwiseColorPlacement<
		placement_algorithm::StepwiseColorPlacementDefaultAttributes<Color> >;

	common::Random<std::mt19937_64> rng(seed);
	Tree best;
	double bestScore = -1e300;
	for (size_t s = 0; s < nStarts; ++s) {
		std::vector<size_t> order = rng.randomTaxonOrder(data.nTaxa());
		Tree tree;
		tree.emplaceRoot(Tree::LEAF_ID, order[0]);
		tree.emplaceRoot(Tree::LEAF_ID, order[1]);
		for (size_t i = 2; i < order.size(); ++i) {
			Placement pl(color, tp, tree, 0);
			pl.place(order[i]);
		}
		Placement pl(color, tp, tree, 0);
		double sc = pl.scoreTree();
		if (sc > bestScore) { bestScore = sc; best = tree.deepCopy(); }
	}
	auto T2 = Clock::now();

	if (rootRefine) {
		auto pt = wtriper::buildPrecountedTriplets<Data>(data);
		auto T2b = Clock::now();
		auto g = wtriper::UnrootedView::from(best);
		Tree bestRoot = best;
		double bestRootScore = wtriper::treeScoreFromPrecounted<Tree, wtriper::TripletWeights>(best, pt, nullptr);
		for (int u = 0; u < (int)g.v.size(); ++u) {
			for (int v : g.v[(size_t)u].adj) if (u < v) {
				Tree cand = g.rerootAtEdge(u, v);
				double sc = wtriper::treeScoreFromPrecounted<Tree, wtriper::TripletWeights>(cand, pt, nullptr);
				if (sc > bestRootScore) { bestRootScore = sc; bestRoot = std::move(cand); }
			}
		}
		best = std::move(bestRoot);
		bestScore = bestRootScore;
		auto T2c = Clock::now();
		if (printTime) std::cerr << "[time] precount=" << secs(T2, T2b) << " rootRefine=" << secs(T2b, T2c) << "\n";
	}
	auto T3 = Clock::now();
	if (printTime) {
		std::cerr << "[time] read=" << secs(T0, T1)
		          << " search=" << secs(T1, T2)
		          << " total=" << secs(T0, T3) << " score=" << bestScore << "\n";
	}
	best.displaySimpleNewick(std::cout);
	std::cout << "\n";
	return 0;
}
