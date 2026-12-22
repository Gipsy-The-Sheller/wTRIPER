#ifndef WTRIPER_WTRIPER_HPP
#define WTRIPER_WTRIPER_HPP

// wTRIPER core umbrella header.
//   data.hpp      : SharedConstDataT, Element, readAlignment (reuses ASTER2 parser)
//   score.hpp     : TripletColor (rooted three-leaf stepwise score, STEPWISE_COLORABLE)
//   weights.hpp   : vertical (site) and horizontal (triplet) weighting functions
//   triplets.hpp  : pre-counted rooted triplets + triplet-multiplier injection
//   support.hpp   : postorder DP for rooted-triplet concordance/discordance/support
//   root_move.hpp : BigPulleyMove (geometric-decay extended root-reset operator)

#include "data.hpp"
#include "weights.hpp"
#include "triplets.hpp"
#include "score.hpp"
#include "support.hpp"
#include "root_move.hpp"

#endif // WTRIPER_WTRIPER_HPP
