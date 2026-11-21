! FABM host configuration of the box driver (src/drivers/box).
! Domain (nlayer, nbox): depth is dimension 1 and is the vectorised dimension, so every FABM call works on one box
! column. Vertical order is bottom -> surface (as GOTM and MUSE): slot nlayer is the surface layer of every box, and
! the bottom slot of box b is nlayer + 1 - kbot(b), where kbot is the box operator's bottom layer counted from the
! surface. The bottom index therefore varies per box; there is no mask (slots below the bottom are skipped).

#define _FABM_DIMENSION_COUNT_ 2
#define _FABM_DEPTH_DIMENSION_INDEX_ 1
#define _FABM_VECTORIZED_DIMENSION_INDEX_ 1

#define _FABM_VERTICAL_BOTTOM_TO_SURFACE_
#define _FABM_BOTTOM_INDEX_ -1

#define _FABM_CONTIGUOUS_

#include "fabm.h"
