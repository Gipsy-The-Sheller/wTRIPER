#ifndef WTRIPER_WTRIPER_HPP
#define WTRIPER_WTRIPER_HPP

// wTRIPER core umbrella header.
//   data.hpp      : SharedConstDataT, Element, readAlignment (reuses ASTER2 parser)
//   score.hpp     : TripletColor (rooted three-leaf stepwise score, STEPWISE_COLORABLE)
//   weights.hpp   : vertical (site) and horizontal (triplet) weighting functions
//   triplets.hpp  : pre-counted rooted triplets + triplet-multiplier injection
//   support.hpp   : postorder DP for rooted-triplet concordance/discordance/support
//   tcf.hpp       : complete tCF1/tCF2/tCF3 annotation + NEXUS/blob writers
//   culength.hpp  : local-sister tCF -> coalescent-unit (CU) and species-tree substitution-unit (SU) branch lengths
//   triper_net.hpp: experimental level-1 reticulation detection (TRIPER_NET)
//   root_move.hpp : BigPulleyMove (geometric-decay extended root-reset operator)

#include "data.hpp"
#include "weights.hpp"
#include "triplets.hpp"
#include "score.hpp"
#include "support.hpp"
#include "tcf.hpp"
#include "culength.hpp"
#include "triper_net.hpp"
#include "root_move.hpp"

#endif // WTRIPER_WTRIPER_HPP
