"""Exact 0/1 knapsack solver (make.fun program/v1 entry).

Reads the batch of cases from the single /input/<id>.in file and writes one
answer line per case to /output/<id>.out. Standard input is closed and
standard output is not read, so all I/O is through those files.

Per case the solver picks the cheapest exact method for the bounds the case
meets: DP over capacities, DP over values, meet in the middle, or the plain
sum when every usable item fits. Usable means weight <= capacity; items of
value 0 can never help and are dropped, and within one weight class only the
best few items can ever be used, which keeps large small-capacity batches
fast. Everything is deterministic: same input bytes give same output bytes.
"""

import os
from bisect import bisect_right

_INF = 1 << 62


def _dp_weight(items, cap):
    """Max value with capacity cap; items are (weight, value) pairs.

    Classic 0/1 DP over capacities, updated in place from high to low so no
    item is used twice. The tight reversed loop is the fastest shape this
    has in pure Python: the map-based version spends its time copying the
    table twice per item, and a forward copy per item is no faster either.
    """
    dp = [0] * (cap + 1)
    _range = range
    for w, v in items:
        d = dp
        for c in _range(cap, w - 1, -1):
            nv = d[c - w] + v
            if nv > d[c]:
                d[c] = nv
    return dp[cap]


def _dp_value(items, cap, total_value):
    """Max value with capacity cap, DP over values: dp[x] is the least weight
    reaching value exactly x. Same in-place reversed loop as _dp_weight."""
    dp = [_INF] * (total_value + 1)
    dp[0] = 0
    _range = range
    for w, v in items:
        d = dp
        for x in _range(total_value, v - 1, -1):
            nw = d[x - v] + w
            if nw < d[x]:
                d[x] = nw
    ans = total_value
    while dp[ans] > cap:
        ans -= 1
    return ans


def _mitm(items, cap):
    """Meet in the middle for at most ~30 items: enumerate both halves, drop
    every subset pair another pair beats on both weight and value, then match
    each left pair with the best right pair that still fits (binary search)."""
    half = len(items) // 2
    left = items[:half]
    right = items[half:]

    def subsets(part):
        subs = [(0, 0)]
        for w, v in part:
            subs += [(sw + w, sv + v) for sw, sv in subs if sw + w <= cap]
        subs.sort()
        kept = []
        best = -1
        for sw, sv in subs:
            if sv > best:
                kept.append((sw, sv))
                best = sv
        return kept

    a = subsets(left)
    b = subsets(right)
    b_w = [p[0] for p in b]
    b_v = [p[1] for p in b]
    ans = 0
    for sw, sv in a:
        i = bisect_right(b_w, cap - sw) - 1
        if i >= 0:
            tot = sv + b_v[i]
            if tot > ans:
                ans = tot
    return ans


def _solve_case(items, cap, sum_w, sum_v):
    """items: usable (weight, value) pairs with value > 0. sum_w/sum_v are
    their totals. Returns the exact optimum."""
    n = len(items)
    if n == 0 or cap == 0:
        return 0
    if sum_w <= cap:
        return sum_v
    # Within one weight class only the top floor(cap / w) items by value can
    # ever be taken, so drop the rest; this is what keeps huge batches with
    # a small capacity cheap. Skip it for small inputs where sorting costs
    # more than it saves.
    if n > 100:
        items = sorted(items, key=lambda p: (p[0], -p[1]))
        kept = []
        cur_w = -1
        limit = 0
        count = 0
        for w, v in items:
            if w != cur_w:
                cur_w = w
                limit = cap // w
                count = 0
            if count < limit:
                kept.append((w, v))
                count += 1
        items = kept
        n = len(items)
        if n == 0:
            return 0
        sum_v = 0
        for _w, _v in items:
            sum_v += _v
    # Cheapest exact method for this case. The bounds guarantee at least one
    # of the first three is feasible; the frontier fallback covers anything
    # unexpected rather than failing.
    cost_w = n * cap
    cost_v = n * sum_v
    cost_m = (1 << (n // 2 + 1)) if n <= 30 else None
    if cost_m is not None and cost_m <= cost_w and cost_m <= cost_v:
        return _mitm(items, cap)
    if cost_w <= cost_v:
        if cost_w <= 2_000_000:
            return _dp_weight(items, cap)
        if cost_v <= 2_000_000:
            return _dp_value(items, cap, sum_v)
    else:
        if cost_v <= 2_000_000:
            return _dp_value(items, cap, sum_v)
        if cost_w <= 2_000_000:
            return _dp_weight(items, cap)
    if cost_m is not None:
        return _mitm(items, cap)
    # Fallback: Pareto frontier of (weight, value) pairs, built item by item.
    # Equal weights collapse to their best value, so the frontier stays small.
    frontier = [(0, 0)]
    for w, v in items:
        cand = [(pw + w, pv + v) for pw, pv in frontier if pw + w <= cap]
        merged = sorted(frontier + cand)
        frontier = []
        best = -1
        for pw, pv in merged:
            if frontier and frontier[-1][0] == pw:
                if pv > frontier[-1][1]:
                    frontier[-1] = (pw, pv)
                    best = pv
            elif pv > best:
                frontier.append((pw, pv))
                best = pv
    return frontier[-1][1]


def main():
    in_dir = "/input"
    out_dir = "/output"
    names = sorted(os.listdir(in_dir))
    in_name = None
    for name in names:
        if name.endswith(".in"):
            in_name = name
            break
    if in_name is None:
        return
    with open(os.path.join(in_dir, in_name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    if not nums:
        return
    t = nums[0]
    idx = 1
    out = []
    append = out.append
    for _ in range(t):
        n = nums[idx]
        cap = nums[idx + 1]
        idx += 2
        items = []
        sum_w = 0
        sum_v = 0
        for _i in range(n):
            w = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if w <= cap and v > 0:
                items.append((w, v))
                sum_w += w
                sum_v += v
        append(str(_solve_case(items, cap, sum_w, sum_v)))
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, in_name[:-3] + ".out")
    with open(out_path, "wb") as fh:
        fh.write(("\n".join(out) + "\n").encode())
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
