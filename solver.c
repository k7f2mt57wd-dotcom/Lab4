/*
 * solver.c - Cache Lab Bonus: reverse-engineer a mystery cache.
 *
 * We are given an unknown cache (32-bit addresses) and may only probe it
 * with cache_load/cache_store, watching hit (1) vs miss (0), plus
 * cache_flush to reset it.  The parameters to recover are:
 *     b   block offset bits         (3..7)
 *     s   set index bits            (1..9)
 *     E   lines per set             (1,2,3,4,5,6,8,12,16)
 *     policy   LRU / FIFO / RANDOM  (not graded when E == 1)
 *     write_allocate                1 or 0
 *
 * Address layout: low b bits = block offset, next s bits = set index,
 * the rest = tag.
 */
#include "solver.h"

/*
 * set_capacity - With the (guessed) set index width s_guess, measure how many
 *     distinct blocks that all map to set 0 the cache can hold before it
 *     starts evicting.  Blocks B_k = k << (b + s_guess) have set index
 *     (k << s_guess) & (2^s - 1): when s_guess >= s this is 0 for every k,
 *     so all of them land in set 0.
 *
 *     For a real cache with E lines: loading block 0 then blocks 1..j keeps
 *     block 0 resident exactly as long as j < E, because every miss fills
 *     the lowest-numbered invalid line and only once all E lines are valid
 *     does an eviction occur.  Hence the first j for which block 0 stops
 *     hitting is E.  Under RANDOM the victim is arbitrary, so block 0 may
 *     survive a bit longer; to stay robust we repeat each measurement and
 *     report the smallest j that ever evicted block 0.
 *
 *     If s_guess < s the blocks spread across 2^(s - s_guess) sets, so the
 *     measured capacity is E << (s - s_guess).  This monotone relationship
 *     lets us pin down s.
 */
static int set_capacity(int b, int s_guess)
{
    int j, r;
    int reps = (s_guess == 9) ? 60 : 30;   /* set 9 measures E, use more reps */

    for (j = 1; j <= 16; j++) {
        for (r = 0; r < reps; r++) {
            int k;
            cache_flush();
            cache_load(0u);
            for (k = 1; k <= j; k++)
                cache_load((uint32_t)(k << (b + s_guess)));
            if (!cache_load(0u))
                return j;   /* block 0 evicted: capacity is j */
        }
    }
    return 17;               /* never evicted within the range */
}

void solve(void)
{
    int b, s, E;
    int policy, write_allocate;

    /* ---- 1. Block offset bits b ------------------------------------- */
    b = 0;
    cache_flush();
    cache_load(0u);
    while (b < 8 && cache_load(1u << b))
        b++;

    /* ---- 2. Lines per set E and set index bits s -------------------- */
    /* s_guess = 9 is >= s always, so it measures the true E directly. */
    E = set_capacity(b, 9);
    /* The smallest s_guess whose capacity equals E is the true s: for any
       smaller s_guess the blocks spread out and the capacity comes out as
       E << (s - s_guess) > E. */
    for (s = 1; s <= 9; s++) {
        if (set_capacity(b, s) == E)
            break;
    }
    if (E > 16)
        E = 16;
    if (s > 9)
        s = 9;

    /* ---- 3. Write allocate ------------------------------------------ */
    /* A store miss followed by a load: with write-allocate the store brings
       the block in and the load hits; without it the block is not allocated
       and the load still misses. */
    cache_flush();
    cache_store(0u);
    write_allocate = cache_load(0u);

    /* ---- 4. Replacement policy -------------------------------------- */
    policy = POLICY_LRU;    /* arbitrary when E == 1 */
    if (E > 1) {
        /* Fill set 0 with blocks 0..E-1, touch block 0 (updates LRU only),
           then bring in block E (evicts one victim).  Reading block 1 then
           tells LRU apart from FIFO:
             - LRU  evicts the least-recently-used line, i.e. block 1 (block 0
                    was just touched), so block 1 misses.
             - FIFO evicts the earliest-inserted line, i.e. block 0, so block 1
                    still hits.
           Under RANDOM the victim is arbitrary, so block 1 hits sometimes and
           misses sometimes across trials.  We classify a stable result as
           deterministic and a mixed one as RANDOM. */
        int step = 1 << (b + s);
        int hits = 0, misses = 0;
        int trials = 40;
        int t, j;
        for (t = 0; t < trials; t++) {
            cache_flush();
            for (j = 0; j < E; j++)
                cache_load((uint32_t)(j * step));
            cache_load(0u);                   /* touch block 0 */
            cache_load((uint32_t)(E * step)); /* bring in a new block */
            if (cache_load((uint32_t)step))   /* read block 1 once */
                hits++;
            else
                misses++;
        }
        if (hits == 0)
            policy = POLICY_LRU;
        else if (misses == 0)
            policy = POLICY_FIFO;
        else
            policy = POLICY_RANDOM;
    }

    report(b, s, E, policy, write_allocate);
}
