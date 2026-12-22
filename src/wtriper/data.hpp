#ifndef WTRIPER_DATA_HPP
#define WTRIPER_DATA_HPP

// =============================================================================
//  wTRIPER core data structures
//
//  Reuses ASTER2's:
//    - common::AnnotatedBinaryTree      (rooted binary tree + attributes)
//    - common::taxonName2ID             (taxon name <-> id)
//    - aligment_utilities::AlignmentParser (FASTA / Phylip / file list)
//
//  The site-count layout follows ASTER2's caster::Color::SharedConstData:
//  the alignment is cut into "elements" (chunks) and each element stores
//  cnts[iRow][iPos][base] with taxon2row mapping taxon -> row.  This keeps
//  the stepwise-colorable search engine (placement / NNI) reusable.
// =============================================================================

#include "common.hpp"
#include "alignment_utilities.hpp"

namespace wtriper {

using std::size_t;
using std::array;
using std::vector;
using std::string;

using index_t = long long;
using score_t = double;

// Count types for the stepwise colorable interfaces (see score.hpp).
using cnt_taxon_t = unsigned short;   // observations of one base for one taxon at one site
using cnt_t = unsigned int;           // group-level summed counts
using cnt4_t = unsigned long long;    // binomial / product accumulators

struct DefaultColorAttributes {
	using score_t = wtriper::score_t;
	using cnt_taxon_t = wtriper::cnt_taxon_t;
	using cnt_t = wtriper::cnt_t;
	using cnt4_t = wtriper::cnt4_t;
	using index_t = wtriper::index_t;
	static inline score_t constexpr ZERO = 0;
	static inline score_t constexpr EPSILON = 1e-3;
};

// -----------------------------------------------------------------------------
//  SharedConstDataT<ParentClass>
//
//  ParentClass is filled by the Color class that owns the data (required by
//  ASTER2's STEPWISE_COLORABLE concept: `T::SharedConstData::ParentClass`).
// -----------------------------------------------------------------------------
template<class Parent>
struct SharedConstDataT {
	using ParentClass = Parent;

	struct Element {
		index_t iGenomePosBegin = 0;   // global offset of this chunk
		index_t nPos = 0;              // number of sites in this chunk
		// cnts[iRow][iPos][iNucleotide]: number of observed copies of A,C,G,T
		vector<vector<array<cnt_taxon_t, 4> > > cnts;
		// taxon2row[iTaxon] -> iRow, or -1 if the taxon is absent in this alignment
		vector<index_t> taxon2row;

		bool hasTaxon(size_t iTaxon) const noexcept {
			return iTaxon < taxon2row.size() && taxon2row[iTaxon] >= 0;
		}
	};

	vector<Element> elements;
	index_t nGenomePos = 0;   // total number of sites across all chunks
	size_t nTaxa_ = 0;

	// Vertical (site-level) weights, one per global site position.
	// Default 1.0.  Set via setUniformSiteWeights / applyVerticalWeights.
	vector<double> siteWeights;

	size_t nElements() const noexcept { return elements.size(); }
	size_t nTaxa() const noexcept { return nTaxa_; }

	double siteWeight(index_t iGenomePos) const noexcept {
		if (iGenomePos >= 0 && iGenomePos < (index_t)siteWeights.size())
			return siteWeights[(size_t)iGenomePos];
		return 1.0;
	}

	void setUniformSiteWeights(double w = 1.0) {
		// Uniform unit weights are represented by an empty vector: siteWeight()
		// falls back to 1.0, and hot scoring loops can take a branch-free path.
		if (w == 1.0) siteWeights.clear();
		else siteWeights.assign((size_t)nGenomePos, w);
	}

	void setSiteWeights(vector<double> const& w) {
		if ((index_t)w.size() != nGenomePos)
			throw std::invalid_argument("wTRIPER: site weight length mismatch");
		siteWeights = w;
	}
};

// -----------------------------------------------------------------------------
//  Alignment reader
//
//  Accepts the same inputs as ASTER2/CASTER (single FASTA, Phylip, list of
//  FASTA files, vertically concatenated alignments).  Missing / ambiguous
//  symbols are skipped.  Multiple sequences of the same taxon share one row
//  and accumulate counts (multisample / allele-count convention).
// -----------------------------------------------------------------------------
template<class DataClass>
DataClass readAlignment(string const& file, size_t chunkSize = 10000) {
	DataClass data;
	aligment_utilities::AlignmentParser ap(file, 2);
	while (ap.nextAlignment()) {
		size_t nSites = ap.getLength();
		if (nSites == 0) continue;

		struct Row { size_t iTaxon; string seq; };
		vector<Row> rows;
		size_t maxTaxon = 0;
		while (ap.nextSeq()) {
			size_t iTaxon = common::taxonName2ID[ap.getName()];
			maxTaxon = std::max(maxTaxon, iTaxon + 1);
			rows.push_back({ iTaxon, ap.getSeq() });
		}
		size_t nTaxaHere = std::max(data.nTaxa_, maxTaxon);

		vector<index_t> taxon2row(nTaxaHere, -1);
		vector<size_t> rowTaxon;
		for (auto const& r : rows) {
			if (taxon2row[r.iTaxon] < 0) {
				taxon2row[r.iTaxon] = (index_t)rowTaxon.size();
				rowTaxon.push_back(r.iTaxon);
			}
		}
		size_t nRows = rowTaxon.size();
		size_t nChunk = (nSites + chunkSize - 1) / chunkSize;
		for (size_t ci = 0; ci < nChunk; ++ci) {
			size_t s = ci * nSites / nChunk;
			size_t t = (ci + 1) * nSites / nChunk;
			typename DataClass::Element e;
			e.iGenomePosBegin = data.nGenomePos;
			e.nPos = (index_t)(t - s);
			e.cnts.assign(nRows, vector<array<cnt_taxon_t, 4> >((size_t)e.nPos));
			e.taxon2row = taxon2row;
			for (auto const& r : rows) {
				size_t iRow = (size_t)taxon2row[r.iTaxon];
				for (size_t j = 0; j < (size_t)e.nPos; ++j) {
					switch (r.seq[s + j]) {
						case 'A': e.cnts[iRow][j][0] += 1; break;
						case 'C': e.cnts[iRow][j][1] += 1; break;
						case 'G': e.cnts[iRow][j][2] += 1; break;
						case 'T': e.cnts[iRow][j][3] += 1; break;
						default: break; // '-', 'N', ambiguity codes
					}
				}
			}
			data.elements.push_back(std::move(e));
			data.nGenomePos += (index_t)(t - s);
		}
		data.nTaxa_ = std::max(data.nTaxa_, nTaxaHere);
	}
	data.setUniformSiteWeights(1.0);
	return data;
}

// -----------------------------------------------------------------------------
//  Small tree helpers (AnnotatedBinaryTree's nodes()/leaves() are non-const,
//  so we provide a const-friendly preorder walk here).
// -----------------------------------------------------------------------------
namespace detail {

inline void collectPreorder(common::AnnotatedBinaryTree::Node* node,
                            vector<common::AnnotatedBinaryTree::Node*>& out) {
	if (!node) return;
	out.push_back(node);
	if (!node->isLeaf()) {
		collectPreorder(node->leftChild(), out);
		collectPreorder(node->rightChild(), out);
	}
}

inline vector<common::AnnotatedBinaryTree::Node*>
preorder(common::AnnotatedBinaryTree const& tree) {
	vector<common::AnnotatedBinaryTree::Node*> out;
	if (!tree.empty()) collectPreorder(tree.root(), out);
	return out;
}

} // namespace detail

} // namespace wtriper

#endif // WTRIPER_DATA_HPP
