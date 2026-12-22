// Minimal wTRIPER draft driver / smoke test.
//
//   usage: wtriper <alignment> [kappa]
//
// Reuses ASTER2's AlignmentParser + AnnotatedBinaryTree + StepwiseColorPlacement.
// Steps: read alignment -> optional vertical weights -> greedy random-order
// placement using the rooted-triplet TripletColor -> score -> RT support ->
// one BigPulley root move demo.  If kappa = gamma / lambda_2 is supplied
// (kappa = 2 theta / 3 under JC69), also writes the SU branch-length NEXUS.

#include "wtriper/wtriper.hpp"
#include "placement_algorithm.hpp"

#include <iostream>

int main(int argc, char* argv[]) {
	if (argc < 2) {
		std::cerr << "usage: wtriper <alignment> [kappa]\n";
		return 1;
	}
	std::string file = argv[1];

	using Attrs = wtriper::DefaultColorAttributes;
	using Color = wtriper::TripletColor<Attrs>;
	using Data = Color::SharedConstData;
	using Tree = common::AnnotatedBinaryTree;

	Data data = wtriper::readAlignment<Data>(file, 10000);
	size_t nTaxa = data.nTaxa();
	std::cout << "[wtriper] taxa=" << nTaxa << " sites=" << data.nGenomePos
	          << " elements=" << data.nElements() << "\n";
	if (nTaxa < 3 || data.nGenomePos == 0) {
		std::cerr << "[wtriper] need at least 3 taxa and 1 site\n";
		return 1;
	}

	// ------------------------------------------------------------------
	// Vertical weighting demo: equal-count entropy bins (default weights 1).
	// Uncomment to actually apply (default currently uniform weights 1):
	//   auto vw = wtriper::buildVerticalWeights<Data>(data, 4, wtriper::RateProxy::Entropy);
	//   wtriper::applyVerticalWeights(data, vw);
	// ------------------------------------------------------------------

	Color color(data);
	thread_pool::ThreadPool<double, thread_pool::SimpleScheduler> tp(1, 0, data.nElements());

	using Placement = placement_algorithm::StepwiseColorPlacement<
		placement_algorithm::StepwiseColorPlacementDefaultAttributes<Color> >;

	// ------------------------------------------------------------------
	// 1. Build a rooted starting tree by greedy random-order placement,
	//    reusing ASTER2's StepwiseColorPlacement + optimalPlacementSubtree DP.
	// ------------------------------------------------------------------
	Tree tree;
	for (size_t t = 0; t < nTaxa; ++t) {
		if (tree.leaves().size() < 2) tree.emplaceRoot(Tree::LEAF_ID, t);
		else {
			Placement pl(color, tp, tree, 0);
			pl.place(t);
		}
	}
	{
		Placement pl(color, tp, tree, 0);
		double sc = pl.scoreTree();
		std::cout << "[wtriper] rooted-triplet score = " << sc << "\n";
	}

	// ------------------------------------------------------------------
	// 2. RT support: one postorder DP pass.
	// ------------------------------------------------------------------
	auto sup = wtriper::computeRTSupport(tree, data);
	std::cout << "[wtriper] total concordant=" << sup.totalConcordant
	          << " discordant=" << sup.totalDiscordant << "\n";

	// Complete rooted-triplet concordance factors (tCF1 / tCF2 / tCF3)
	auto tcf = wtriper::computeTripletCF(tree, data);
	std::cout << "[wtriper] NEXUS tree with tCF1/2/3:\n";
	wtriper::detail::TCFWriteOptions tcfOpt;
	tcfOpt.withFlow = true;
	std::cout << wtriper::treeToNexusTCF(tree, "species_tree", tcfOpt);

	// ASTRAL-like blob version: contract low-tCF1 / asymmetric nodes into polytomies
	wtriper::BlobOptions blobOpt;
	blobOpt.minTCF1 = 0.5;
	blobOpt.contractAsymmetric = true;
	blobOpt.withFlow = true;
	std::cout << "[wtriper] NEXUS blob tree (tCF1<0.5 or |Z|>1.96 contracted):\n";
	std::cout << wtriper::treeToNexusBlob(tree, "species_tree_blob", blobOpt);

	// Coalescent-unit branch lengths (local sister tripartition tCFs)
	auto cu = wtriper::estimateCULengths(tree, data);
	std::cout << "[wtriper] NEXUS tree with CU branch lengths (" << cu.nValid << " internal edges):\n";
	std::cout << wtriper::treeToNexusCU(tree, "species_tree_cu", true);

	// Species-tree SU branch lengths: Delta = 3 kappa x / 4 (JC69: kappa = 2 theta/3)
	if (argc >= 3) {
		double kappa = std::stod(argv[2]);
		auto su = wtriper::annotateSULengths(tree, cu, kappa);
		std::cout << "[wtriper] NEXUS tree with species-tree SU branch lengths (kappa="
		          << kappa << ", " << su.nValid << " internal edges):\n";
		std::cout << wtriper::treeToNexusSU(tree, "species_tree_su", true);
	}

	// Experimental TRIPER_NET: putative level-1 reticulation between branches
	wtriper::TriperNetOptions netOpt;
	auto net = wtriper::inferTriperNet(tree, data, netOpt);
	std::cout << wtriper::triperNetReport(net);

	// ------------------------------------------------------------------
	// 3. Pre-counted triplets + horizontal triplet multipliers.
	//    Injection point 2: Score_w(T) = sum_{abc} w_{abc} * x_{abc}^{T}.
	// ------------------------------------------------------------------
	auto pt = wtriper::buildPrecountedTriplets<Data>(data);
	double scoreFromTable = wtriper::treeScoreFromPrecounted<common::AnnotatedBinaryTree, wtriper::TripletWeights>(tree, pt, nullptr);
	std::cout << "[wtriper] pre-counted triplet score (unit multipliers) = " << scoreFromTable << "\n";

	// Horizontal triplet weights (draft O(n^3 L) estimator; small n only).
	if (nTaxa <= 8) {
		auto tw = wtriper::estimateTripletWeights<Data>(data);
		double wscore = wtriper::treeScoreFromPrecounted<common::AnnotatedBinaryTree, wtriper::TripletWeights>(tree, pt, &tw);
		std::cout << "[wtriper] triplet-multiplier weighted score = " << wscore << "\n";
		std::cout << "[wtriper] sample triplet weights (z2):\n";
		for (size_t a = 0; a < nTaxa && a < 3; ++a)
			for (size_t b = a + 1; b < nTaxa && b < 4; ++b)
				for (size_t c = b + 1; c < nTaxa && c < 5; ++c)
					std::cout << "  (" << a << "," << b << "," << c << ") -> " << tw(a, b, c) << "\n";
	}

	// ------------------------------------------------------------------
	// 4. BigPulley root move demo (unrooted topology unchanged).
	// ------------------------------------------------------------------
	common::Random<std::mt19937_64> rng(20261222ULL);
	wtriper::BigPulleyMove bp;
	bp.lambda = 0.25;
	auto moved = bp.propose(tree, rng);
	std::cout << "[wtriper] after BigPulley: ";
	moved.displaySimpleNewick(std::cout);
	std::cout << "\n";

	return 0;
}
