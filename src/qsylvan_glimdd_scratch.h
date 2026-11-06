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

/**
 * Per-worker scratch memory of the generalised LIMDD.
 *
 * The routines on labels and modules compute on dense matrices and decoded
 * labels, whose size depends on the group and the level: about 19 KB for one
 * Howell form at k = 0 on 64 qubits, tens of MB at k = 1 on 44. A routine
 * takes its memory from its worker's arena, last in, first out:
 *
 *     glimdd_frame_t f = glimdd_scratch_open();
 *     void *p = glimdd_scratch_alloc(bytes);
 *     ...
 *     glimdd_scratch_close(f);
 *
 * THE RULE
 *
 * No frame stays open across a SPAWN, SYNC or CALL of a Lace task, and no
 * pointer into the arena outlives its frame or leaves the library function
 * that opened it. Frames stay short and memory bounded, and a Lace task can
 * assert glimdd_scratch_depth() == 0 at its entry.
 *
 * THE MEMORY
 *
 * An arena is a header and a list of chunks, each from sylvan_alloc_padded, so
 * no other allocation shares their cache lines, and each made and written only
 * by the worker that owns it. So an arena adds no cache line that two workers
 * write. The owner makes its arena at its first frame. Chunks never move, so a
 * block stays where it is until its frame closes, and they are kept for reuse
 * until glimdd_scratch_quit. When no chunk has room a new one is appended, of
 * max(2 x the last, the request).
 *
 * An arena holds at most GLIMDD_SCRATCH_MAX bytes of chunks (from the
 * environment, a number of bytes, read when the worker opens its first frame;
 * by default 1 GiB). A request that does not fit within that stops the run with
 * a message naming the request: chunks are appended up to the limit exactly,
 * and what the kept chunks hold counts, even where they are idle. Under
 * AddressSanitizer a chunk allocates about twice the bytes it counts for (see
 * glimdd_scratch_alloc), so that the limit stops a run at the same requests.
 *
 * Any thread can open frames; none of this needs a Lace worker. Only
 * glimdd_scratch_quit is a Lace matter, see there.
 */

#ifndef QSYLVAN_GLIMDD_SCRATCH_H
#define QSYLVAN_GLIMDD_SCRATCH_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

struct glimdd_chunk;

/** Where the arena stood when a frame opened, for glimdd_scratch_close. */
typedef struct glimdd_frame {
    struct glimdd_chunk *chunk;
    size_t used;
    size_t depth;
} glimdd_frame_t;

/** Open a frame. The worker's first one makes its arena. */
glimdd_frame_t glimdd_scratch_open(void);

/**
 * A block of <bytes> bytes in the innermost open frame, 16-byte aligned and
 * valid until that frame closes; 0 bytes also gives a block of its own. Its
 * contents are undefined: a new chunk is zeroed but a kept one is not, so a
 * Debug build fills every block with 0xa5, to show a routine that relies on
 * zeroes. Under AddressSanitizer only the block itself is addressable, and a
 * gap as long as the rounded block follows it: an access after its frame closes
 * is reported, and so is one just before its start, or past its end by less than
 * the gap, which covers one row past a matrix. Further off it can land in another
 * live block. In every other build a block starts where the one before it ended,
 * rounded up to 16.
 */
void *glimdd_scratch_alloc(size_t bytes);

/**
 * Close a frame and free every block allocated since it opened. Frames close in
 * the reverse of the order they opened, which a Debug build asserts.
 */
void glimdd_scratch_close(glimdd_frame_t f);

/** The calling thread's open frames; 0 before its first frame and after quit. */
size_t glimdd_scratch_depth(void);

/**
 * Every Lace worker frees its own arena (a TOGETHER task), and so does the
 * caller if it is no worker. Call it with no frame open anywhere; another
 * thread's arena stays. The next frame makes a new arena, so a second quit does
 * nothing. Call it from a Lace worker or from outside Lace.
 */
void glimdd_scratch_quit(void);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_SCRATCH_H
