/* SPDX-License-Identifier: MIT */
#ifndef OBUINA_SIGNAL_INTERNAL_H
#define OBUINA_SIGNAL_INTERNAL_H
#include "obuina.h"

#define BT_D_DEFAULT_SIMULATIONS 1000u

/* Let the dispatcher report the fallback once the call has returned. */
crpx_status bt_signal_d_run(const crpx_tree *tree, const size_t *states, size_t simulations,
                           uint64_t seed, bool keep_samples, bool *used_fallback, bt_signal_result **out);
#endif
