/*
 * Copyright 2026 System Verification Lab, LIACS, Leiden University
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

/*
 * When the canonical form is applied: the policy and the high-determinism
 * switch of qsylvan_limdd_canon.h, and the per-worker work counter that
 * schedules a deferred rebuild. Apart from the canonical form itself, so that
 * a rebuild of any canonical form over the node table runs under the one
 * policy state, bracketed by limdd_canon_rebuild_begin and _end, as
 * limdd_canonize does.
 */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>

#include <sylvan_int.h>

#include "qsylvan_limdd_canon.h"
#include "qsylvan_limdd_class.h"
#include "qsylvan_limdd_profile.h"

/* Read-mostly: set at configuration time and around a rebuild, read by every
 * makeedge (qsylvan_limdd_canon.h). */
bool limdd_high_determinism = true;

static limdd_canon_policy_t canon_policy = LIMDD_CANON_ALWAYS;
static uint64_t canon_interval = 0;      /* work units between rebuilds */
static uint64_t canon_before = 0, canon_after = 0;

/*
 * The work counter, one cache line per worker.
 *
 * A single counter would be simpler and wrong: the natural thing to count is
 * work done -- nodes made, operations applied -- which happens inside the
 * parallel recursions, so every worker would read-modify-write one line
 * millions of times and spend more on the counting than on the canonical form
 * it is scheduling. Each worker owning a line means no invalidation at all,
 * and the sum is taken only when the driver asks, once per gate.
 */
typedef struct {
    uint64_t n;
    char pad[SYLVAN_SHARING_PAD - sizeof(uint64_t)];
} canon_counter_t;

static canon_counter_t *canon_counters = NULL;
static unsigned canon_nworkers = 0;
/* A rebuild calls makeedge for every node it visits; counting those would
 * schedule the next rebuild immediately. */
static bool canon_in_progress = false;
/* The switch as the rebuild found it, put back when it ends. */
static bool canon_saved = true;

static void
canon_counters_reset(void)
{
    for (unsigned i = 0; i < canon_nworkers; i++) canon_counters[i].n = 0;
}

void
limdd_canon_count(void)
{
    if (canon_counters == NULL || canon_in_progress) return;
    WorkerP *w = lace_get_worker();
    /* The thread that called lace_start is not a worker; its work is counted
     * in slot 0, which no worker uses for anything else while it runs. */
    canon_counters[w ? (unsigned)w->worker : 0].n++;
}

void
limdd_set_canon_policy(limdd_canon_policy_t policy, uint64_t interval)
{
    canon_policy = policy;
    canon_interval = interval ? interval : 1;

    if (canon_counters == NULL) {
        canon_nworkers = (unsigned)lace_workers();
        if (canon_nworkers == 0) canon_nworkers = 1;
        canon_counters = (canon_counter_t *)
            sylvan_alloc_padded(canon_nworkers * sizeof(canon_counter_t));
        if (canon_counters == NULL) {
            fprintf(stderr, "sylvan: out of memory for the LIMDD work counters\n");
            exit(1);
        }
    }
    canon_counters_reset();
    limdd_prof_init();
    /* Deferring means operations run without the orbit search; the lazy form
     * runs it where a comparison needs it, so it keeps it on. */
    limdd_high_determinism = (policy == LIMDD_CANON_ALWAYS || policy == LIMDD_CANON_LAZY);
    /* The lazy form's tables come with the node table, or now if that
     * exists; switching it off takes effect with the next session. */
    limdd_class_request(policy == LIMDD_CANON_LAZY);
    limdd_nodes_attach_class();
}

bool
limdd_canon_is_lazy(void)
{
    return limdd_class_on();
}

void
limdd_canon_last(uint64_t *before, uint64_t *after)
{
    if (before) *before = canon_before;
    if (after)  *after  = canon_after;
}

bool
limdd_canon_due(void)
{
    if (canon_policy == LIMDD_CANON_ALWAYS || canon_policy == LIMDD_CANON_LAZY ||
        canon_policy == LIMDD_CANON_MANUAL) return false;

    uint64_t total = 0;
    for (unsigned i = 0; i < canon_nworkers; i++) total += canon_counters[i].n;
    return total >= canon_interval;
}

void
limdd_set_high_determinism(bool on)
{
    limdd_high_determinism = on;
}

bool
limdd_get_high_determinism(void)
{
    return limdd_high_determinism;
}

void
limdd_canon_rebuild_begin(uint64_t before)
{
    assert(!canon_in_progress && "a rebuild does not run inside another");
    canon_before = before;
    /* makeedge has to do the full job whatever the policy says. */
    canon_saved = limdd_high_determinism;
    limdd_high_determinism = true;
    canon_in_progress = true;
}

void
limdd_canon_rebuild_end(uint64_t after)
{
    assert(canon_in_progress);
    canon_in_progress = false;
    limdd_high_determinism = canon_saved;

    canon_after = after;
    canon_counters_reset();

    if (canon_policy == LIMDD_CANON_ADAPTIVE) {
        /*
         * Tune the interval by what the rebuild was worth. A big reduction
         * means the diagram was carrying a lot that the canonical form would
         * have merged, so go sooner; almost no reduction means the rebuild
         * barely paid for itself, so wait longer. Bounded, so neither runs
         * away.
         */
        const double gain = canon_after ? (double)canon_before / canon_after : 1.0;
        if (gain > 2.0 && canon_interval > 1) canon_interval /= 2;
        else if (gain < 1.2 && canon_interval < (1u << 20)) canon_interval *= 2;
    }
}
