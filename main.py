"""Exact 0/1 knapsack batch solver.

Reads a batch of instances (T, then per instance 'N W' and N lines 'w v')
and writes the exact maximum total value of each instance, one per line.

In grading the batch is read from /input/<id>.in and answers are written to
/output/<id>.out (MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR override the
directories under the local process driver). Without an input directory the
program reads standard input and writes standard output, which is how the
public sample check drives it.
"""

import os
import sys
from bisect import bisect_right
from functools import cmp_to_key
from math import gcd


def _capacity_dp(items, cap):
    """Classic DP over capacities; best when the scaled capacity is small."""
    dp = [0] * (cap + 1)
    for w, v in items:
        dp[w:] = list(map(max, dp[w:], [b + v for b in dp]))
    return dp[cap]


_PACK_SHIFT = 46
_PACK_MASK = (1 << _PACK_SHIFT) - 1


def _pareto_half(part, cap):
    """Pareto-optimal (weight, value) subset sums of one half, packed.

    Each subset sum is one int (weight << 46 | value); both sums stay
    below 2**46 (36 items of at most 10**12), so packed addition never
    carries between the fields. The list grows item by item: the shifted
    copy is merged into the sorted frontier (Timsort merges the two
    runs in C) and dominated states are dropped. Once the frontier is
    large, extraction prunes little (value tracks weight), so it is
    deferred to a single pass at the end. Returns parallel lists sorted
    by weight with strictly increasing values.
    """
    limit = (cap + 1) << _PACK_SHIFT
    mask = _PACK_MASK
    frontier = [0]
    extract = True
    for w, v in part:
        p = (w << _PACK_SHIFT) | v
        lim = limit - p
        shifted = [s + p for s in frontier if s < lim]
        combined = frontier + shifted
        combined.sort()
        if extract:
            out = []
            app = out.append
            best_v = -1
            for s in combined:
                vv = s & mask
                if vv > best_v:
                    best_v = vv
                    app(s)
            frontier = out
            if len(frontier) > 20000:
                extract = False
        else:
            frontier = combined
    ws = []
    vs = []
    app_w = ws.append
    app_v = vs.append
    best_v = -1
    shift = _PACK_SHIFT
    for s in frontier:
        vv = s & mask
        if vv > best_v:
            best_v = vv
            app_w(s >> shift)
            app_v(vv)
    return ws, vs


def _subset_sum_mitm(weights, cap):
    """Subset sum by meet in the middle on weight sums only.

    Each half's sums are built by merging sorted runs; a two-pointer
    sweep then joins the halves.
    """
    def sums(part):
        acc = [0]
        for w in part:
            lim = cap - w
            shifted = [s + w for s in acc if s <= lim]
            acc = acc + shifted
            acc.sort()
        return acc

    half = len(weights) // 2
    a_sums = sums(weights[:half])
    b_sums = sums(weights[half:])
    best = 0
    j = len(b_sums) - 1
    for a in a_sums:
        rem = cap - a
        while b_sums[j] > rem:
            j -= 1
        tot = a + b_sums[j]
        if tot > best:
            best = tot
            if best == cap:
                break
    return best


def _mitm(items, cap):
    """Meet in the middle on Pareto lists of both halves."""
    half = len(items) // 2
    aw, av = _pareto_half(items[:half], cap)
    bw, bv = _pareto_half(items[half:], cap)
    if len(aw) > len(bw):
        aw, bw = bw, aw
        av, bv = bv, av
    best = 0
    j = len(bw) - 1
    for wa, va in zip(aw, av):
        rem = cap - wa
        while bw[j] > rem:
            j -= 1
        tot = va + bv[j]
        if tot > best:
            best = tot
    return best


def _d_bitset(items, cap, scale):
    """Bitset DP over d = value - original weight, or None if unsuitable.

    A solution's value is scale * (scaled weight) + sum(d). When the set
    of achievable d-sums is small (subset sum, profit ceiling, strongly
    correlated, ...), one weight-bitset per d-sum solves the instance
    with big-int shifts in C.
    """
    ds = [v - w * scale for w, v in items]
    achievable = {0}
    for d in ds:
        achievable |= {x + d for x in achievable}
        if len(achievable) > 320:
            return None
    if cap > 600000 or len(items) * len(achievable) > 9000:
        return None
    mask = (1 << (cap + 1)) - 1
    table = {0: 1}
    for (w, _), d in zip(items, ds):
        # Descending d order is not available for arbitrary d signs, so
        # build the next table from a snapshot of the current one.
        nxt = dict(table)
        for dsum, bits in table.items():
            key = dsum + d
            shifted = (bits << w) & mask
            if not shifted:
                continue
            old = nxt.get(key)
            nxt[key] = shifted if old is None else old | shifted
        table = nxt
    best = 0
    for dsum, bits in table.items():
        if not bits:
            continue
        val = (bits.bit_length() - 1) * scale + dsum
        if val > best:
            best = val
    return best


def _subset_sum_bitset(weights, cap):
    """Subset sum (every v == w) with a Python int as the reachable set."""
    bits = 1
    mask = (1 << (cap + 1)) - 1
    for w in weights:
        bits = (bits | (bits << w)) & mask
    return bits.bit_length() - 1


def _prepare(ws, vs, cap):
    """Filter, scale and compress one instance.

    Returns (items, cap, subset_sum, scale) with items a list of (w, v)
    pairs, or (None, answer, False, 1) when the instance is already
    decided. Weights in items are divided by scale; values are untouched.
    """
    items = [(w, v) for w, v in zip(ws, vs) if w <= cap]
    if not items:
        return None, 0, False, 1
    total_w = 0
    total_v = 0
    subset_sum = True
    for w, v in items:
        total_w += w
        total_v += v
        if v != w:
            subset_sum = False
    if total_w <= cap:
        return None, total_v, False, 1

    # Scale weights by their gcd: every feasible load is a multiple of it.
    g = 0
    for w, _ in items:
        g = gcd(g, w)
    if g > 1:
        cap //= g
        items = [(w // g, v) for w, v in items]
    else:
        g = 1

    # Compress identical items by binary splitting (counts capped by cap).
    items.sort()
    packed = []
    i = 0
    n = len(items)
    while i < n:
        w, v = items[i]
        j = i + 1
        while j < n and items[j] == items[i]:
            j += 1
        count = j - i
        max_take = cap // w
        if count > max_take:
            count = max_take
        take = 1
        while count:
            if take > count:
                take = count
            packed.append((w * take, v * take))
            count -= take
            take *= 2
        i = j
    return packed, cap, subset_sum, g


def _ratio_sorted(items):
    """Items by decreasing value/weight, compared exactly by cross products."""
    def cmp(a, b):
        lhs = a[1] * b[0]
        rhs = b[1] * a[0]
        if lhs != rhs:
            return -1 if lhs > rhs else 1
        return -1 if a[1] > b[1] else (1 if a[1] < b[1] else 0)
    return sorted(items, key=cmp_to_key(cmp))


def _lp_bound(ws, vs, cap, skip=-1):
    """Floor of the fractional-knapsack bound over ratio-sorted items."""
    total = 0
    rem = cap
    for i in range(len(ws)):
        if i == skip:
            continue
        w = ws[i]
        if w <= rem:
            rem -= w
            total += vs[i]
        else:
            total += rem * vs[i] // w
            break
    return total


def _lower_bound(ws, vs, cap):
    """Best feasible value from greedy fills plus local improvement."""
    n = len(ws)

    def greedy_fill(taken, weight, value):
        for i in range(n):
            if not taken[i] and ws[i] <= cap - weight:
                taken[i] = True
                weight += ws[i]
                value += vs[i]
        return weight, value

    # Greedy by ratio, skipping items that no longer fit.
    taken = [False] * n
    weight, best = greedy_fill(taken, 0, 0)

    # Break-item swap: drop the least efficient taken items until the
    # first item greedy could not take whole fits, then refill.
    rem = cap
    brk = n
    for i in range(n):
        if ws[i] <= rem:
            rem -= ws[i]
        else:
            brk = i
            break
    if brk < n:
        t2 = [i < brk for i in range(n)]
        w2 = cap - rem
        v2 = sum(vs[i] for i in range(brk))
        drop = brk - 1
        while w2 + ws[brk] > cap and drop >= 0:
            t2[drop] = False
            w2 -= ws[drop]
            v2 -= vs[drop]
            drop -= 1
        if w2 + ws[brk] <= cap:
            t2[brk] = True
            w2 += ws[brk]
            v2 += vs[brk]
            w2, v2 = greedy_fill(t2, w2, v2)
            if v2 > best:
                best = v2
                taken = t2
                weight = w2

    # Local improvement: 1-1 swaps and drop-one/refill rounds.
    for _ in range(3):
        improved = False
        free = cap - weight
        for j in range(n):
            if taken[j]:
                continue
            for i in range(n):
                if taken[i] and vs[j] > vs[i] and ws[j] - ws[i] <= free:
                    taken[i] = False
                    taken[j] = True
                    weight += ws[j] - ws[i]
                    best += vs[j] - vs[i]
                    free = cap - weight
                    improved = True
                    break
        for i in range(n):
            if not taken[i]:
                continue
            t3 = list(taken)
            t3[i] = False
            w3, v3 = greedy_fill(t3, weight - ws[i], best - vs[i])
            if v3 > best:
                best = v3
                taken = t3
                weight = w3
                improved = True
        if not improved:
            break
    return best


class _BudgetExceeded(Exception):
    pass


def _branch_and_bound(ws, vs, cap, incumbent, budget):
    """DFS branch and bound with the LP bound from prefix sums.

    ws/vs are ratio-sorted. Raises _BudgetExceeded past the node budget.
    """
    n = len(ws)
    pref_w = [0] * (n + 1)
    pref_v = [0] * (n + 1)
    for i in range(n):
        pref_w[i + 1] = pref_w[i] + ws[i]
        pref_v[i + 1] = pref_v[i] + vs[i]
    best = incumbent
    stack = [(0, cap, 0)]
    nodes = 0
    while stack:
        i, rem, cur = stack.pop()
        nodes += 1
        if nodes > budget:
            raise _BudgetExceeded
        j = bisect_right(pref_w, pref_w[i] + rem, i, n + 1) - 1
        bound = cur + pref_v[j] - pref_v[i]
        if j < n:
            bound += (rem - (pref_w[j] - pref_w[i])) * vs[j] // ws[j]
        if bound <= best:
            continue
        if j == n:
            best = bound
            continue
        # Exclude branch first so the include branch is explored first.
        stack.append((i + 1, rem, cur))
        if ws[i] <= rem:
            stack.append((i + 1, rem - ws[i], cur + vs[i]))
    return best


def _solve_core(items, cap, incumbent):
    """Exact optimum over the unfixed core items (ratio-sorted)."""
    if not items:
        return 0
    if len(items) <= 22:
        return _mitm(items, cap)
    ws = [w for w, _ in items]
    vs = [v for _, v in items]
    # Branch and bound pays off only when efficiencies differ enough for
    # the LP bound to cut; with a narrow spread go straight to MITM.
    if vs[0] * ws[-1] * 10 >= vs[-1] * ws[0] * 13:
        try:
            return _branch_and_bound(ws, vs, cap, incumbent, 2500)
        except _BudgetExceeded:
            pass
    return _mitm(items, cap)


def solve_one(n, cap, ws, vs):
    items, cap, subset_sum, scale = _prepare(ws, vs, cap)
    if items is None:
        return cap  # _prepare stored the decided answer in the cap slot
    if subset_sum:
        # Value equals original weight, i.e. scaled weight times scale.
        weights = [w for w, _ in items]
        if cap <= 20000000:
            return _subset_sum_bitset(weights, cap) * scale
        return _subset_sum_mitm(weights, cap) * scale
    ans = _d_bitset(items, cap, scale)
    if ans is not None:
        return ans
    if cap * len(items) <= 150000:
        return _capacity_dp(items, cap)

    items = _ratio_sorted(items)
    ws = [w for w, _ in items]
    vs = [v for _, v in items]
    lb = _lower_bound(ws, vs, cap)
    if _lp_bound(ws, vs, cap) <= lb:
        return lb

    # Reduced-cost fixing: an item is fixed when every solution flipping
    # its LP status is bounded by lb (the lb solution stays as fallback).
    core = []
    base_w = 0
    base_v = 0
    for i in range(len(ws)):
        bound_out = _lp_bound(ws, vs, cap, skip=i)
        if bound_out <= lb:
            base_w += ws[i]
            base_v += vs[i]
            continue
        bound_in = vs[i] + _lp_bound(ws, vs, cap - ws[i], skip=i)
        if bound_in <= lb:
            continue
        core.append(items[i])
    if base_w > cap:
        return lb
    core_incumbent = lb - base_v if lb > base_v else 0
    return max(lb, base_v + _solve_core(core, cap - base_w, core_incumbent))


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    t = nums[0]
    pos = 1
    answers = []
    for _ in range(t):
        n = nums[pos]
        cap = nums[pos + 1]
        pos += 2
        ws = nums[pos:pos + 2 * n:2]
        vs = nums[pos + 1:pos + 2 * n:2]
        pos += 2 * n
        answers.append(solve_one(n, cap, ws, vs))
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")
    if in_dir is None and os.path.isdir("/input"):
        in_dir = "/input"
        out_dir = out_dir or "/output"

    data = None
    out_path = None
    if in_dir is not None and os.path.isdir(in_dir):
        names = sorted(name for name in os.listdir(in_dir)
                       if name.endswith(".in"))
        if names:
            with open(os.path.join(in_dir, names[0]), "rb") as fh:
                data = fh.read()
            out_path = os.path.join(out_dir or "/output",
                                    names[0][:-3] + ".out")

    if data is None:
        data = sys.stdin.buffer.read()

    answers = solve_batch(data)
    text = "".join("%d\n" % a for a in answers)

    if out_path is not None:
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
