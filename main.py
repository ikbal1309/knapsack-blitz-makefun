"""Exact 0/1 knapsack solver (make.fun program/v1 entry).

Reads a batch of cases from the single /input/<id>.in file and writes one
optimal integer value per line to /output/<id>.out. Standard input is closed
and standard output is not read.

Strategy per case:
1. Fast C-level all-fit check on sliced weight/value arrays.
2. Bucket pruning per weight class (at most floor(W / w) items per weight w)
   when capacity is small relative to item count, avoiding O(N log N) sorting.
3. Exact rational value/weight sorting (float sort + integer cross-multiply
   fixup), greedy + swap lower bound, and Balas-Zemel / Martello-Toth
   reduced-cost variable fixing using exact integer LP upper bounds.
4. Budgeted iterative DFS branch-and-bound on the reduced core (with optional
   second fixing pass if the lower bound improves).
5. Exact fallback on any remaining core: merge-pruned two-pointer
   meet-in-the-middle (n <= 30), bounded walrus-comprehension DP over
   capacities or values, or Pareto-frontier DP.
"""

import os
from bisect import bisect_right


def _dp_weight(items, cap):
    """Exact 0/1 knapsack DP over capacities with prefix/suffix bounds."""
    items_s = sorted(items)
    n = len(items_s)
    rem_w = [0] * (n + 1)
    s = 0
    for i in range(n - 1, -1, -1):
        s += items_s[i][0]
        rem_w[i] = s

    dp = [0] * (cap + 1)
    hi = 0
    for i in range(n):
        w, v = items_s[i]
        nhi = hi + w
        if nhi > cap:
            nhi = cap
        if nhi > hi:
            val_hi = dp[hi]
            if val_hi:
                dp[hi + 1 : nhi + 1] = [val_hi] * (nhi - hi)
        lo = cap - rem_w[i + 1]
        if lo < w:
            lo = w
        if lo <= nhi:
            dp[lo : nhi + 1] = [
                nv if (nv := b + v) > a else a
                for a, b in zip(dp[lo : nhi + 1], dp[lo - w : nhi + 1 - w])
            ]
        hi = nhi
    return dp[cap]


def _dp_value(items, cap, total_value):
    """Exact 0/1 knapsack DP over values with active-tail pruning."""
    items_s = sorted(items, key=lambda p: p[1])
    inf = cap + 1
    dp = [inf] * (total_value + 1)
    dp[0] = 0
    hi = 0
    for w, v in items_s:
        nhi = hi + v
        dp[v : nhi + 1] = [
            nw if (nw := b + w) < a else a
            for a, b in zip(dp[v : nhi + 1], dp[: nhi + 1 - v])
        ]
        while nhi > 0 and dp[nhi] > cap:
            nhi -= 1
        hi = nhi
    return hi


def _mitm(items, cap):
    """Meet-in-the-middle with incremental Pareto merge and two-pointer match."""
    half = len(items) // 2

    def pareto_subsets(part):
        subs = [(0, 0)]
        for w, v in part:
            n = len(subs)
            lim = n
            while lim > 0 and subs[lim - 1][0] + w > cap:
                lim -= 1
            if lim == 0:
                continue
            res = []
            append = res.append
            i = 0
            j = 0
            best = -1
            while i < n and j < lim:
                wi, vi = subs[i]
                wj = subs[j][0] + w
                vj = subs[j][1] + v
                if wi < wj:
                    if vi > best:
                        append((wi, vi))
                        best = vi
                    i += 1
                elif wj < wi:
                    if vj > best:
                        append((wj, vj))
                        best = vj
                    j += 1
                else:
                    vm = vi if vi >= vj else vj
                    if vm > best:
                        append((wi, vm))
                        best = vm
                    i += 1
                    j += 1
            while i < n:
                wi, vi = subs[i]
                if vi > best:
                    append((wi, vi))
                    best = vi
                i += 1
            while j < lim:
                wj = subs[j][0] + w
                vj = subs[j][1] + v
                if vj > best:
                    append((wj, vj))
                    best = vj
                j += 1
            subs = res
        return subs

    a = pareto_subsets(items[:half])
    b = pareto_subsets(items[half:])
    j = len(b) - 1
    ans = 0
    for sw, sv in a:
        rem = cap - sw
        while j >= 0 and b[j][0] > rem:
            j -= 1
        if j < 0:
            break
        tot = sv + b[j][1]
        if tot > ans:
            ans = tot
    return ans


def _pareto_fallback(items, cap):
    """Exact Pareto-frontier DP fallback."""
    frontier = [(0, 0)]
    for w, v in items:
        cand = [(pw + w, pv + v) for pw, pv in frontier if pw + w <= cap]
        if not cand:
            continue
        merged = sorted(frontier + cand)
        new_f = []
        append = new_f.append
        best = -1
        for pw, pv in merged:
            if new_f and new_f[-1][0] == pw:
                if pv > new_f[-1][1]:
                    new_f[-1] = (pw, pv)
                    best = pv
            elif pv > best:
                append((pw, pv))
                best = pv
        frontier = new_f
    return frontier[-1][1]


def _sort_exact_ratio(items):
    """Sort (w, v) pairs in exact non-increasing order of v / w."""
    items.sort(key=lambda p: p[1] / p[0], reverse=True)
    n = len(items)
    for i in range(1, n):
        w, v = items[i]
        pw, pv = items[i - 1]
        if v * pw > pv * w:
            j = i - 1
            while j >= 0 and v * items[j][0] > items[j][1] * w:
                items[j + 1] = items[j]
                j -= 1
            items[j + 1] = (w, v)


def _bnb(ws, vs, cap, best, budget):
    """Iterative DFS branch-and-bound with exact integer fractional UB.

    Returns (finished, best_found). Items must be sorted in exact
    non-increasing order of v / w.
    """
    n = len(ws)
    nodes = 0
    stack = [(0, cap, 0)]
    pop = stack.pop
    push = stack.append
    while stack:
        i, rem, cv = pop()
        nodes += 1
        if nodes > budget:
            return False, best
        if i == n or rem == 0:
            if cv > best:
                best = cv
            continue
        r = rem
        ub = cv
        k = i
        while k < n and ws[k] <= r:
            r -= ws[k]
            ub += vs[k]
            k += 1
        if k < n:
            ub += (r * vs[k]) // ws[k]
            if ub <= best:
                continue
        else:
            if ub > best:
                best = ub
            continue
        push((i + 1, rem, cv))
        if ws[i] <= rem:
            push((i + 1, rem - ws[i], cv + vs[i]))
    return True, best


def _variable_fix(ws, vs, cap, best):
    """Balas-Zemel / Martello-Toth exact reduced-cost variable fixing.

    ws, vs must be sorted in exact non-increasing order of v / w and have
    sum(ws) > cap. Returns (solved, ans_or_fixed_v, rem_cap, kept_ws, kept_vs).
    """
    n = len(ws)
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    sw = 0
    sv = 0
    for i in range(n):
        sw += ws[i]
        sv += vs[i]
        pw[i + 1] = sw
        pv[i + 1] = sv

    b = bisect_right(pw, cap) - 1
    rem = cap - pw[b]
    base_v = pv[b]
    if rem == 0:
        return True, base_v if base_v > best else best, 0, None, None

    ub0 = base_v + (rem * vs[b]) // ws[b]
    if base_v > best:
        best = base_v

    # Greedy completion from b+1 onward
    r = rem
    cand = base_v
    for i in range(b + 1, n):
        wi = ws[i]
        if wi <= r:
            r -= wi
            cand += vs[i]
            if r == 0:
                break
    if cand > best:
        best = cand

    # Single-swap heuristic: take b and drop one item from 0..b-1
    wb = ws[b]
    if wb <= cap:
        need = wb - rem
        for i in range(b - 1, -1, -1):
            if ws[i] >= need:
                cand2 = base_v - vs[i] + vs[b]
                if cand2 > best:
                    best = cand2
                break

    if best >= ub0:
        return True, best, 0, None, None

    fixed_v = 0
    fixed_w = 0
    kept_w = []
    kept_v = []
    kw_app = kept_w.append
    kv_app = kept_v.append

    # Fix x_i = 1 for i < b if UB(x_i = 0) <= best
    for i in range(b):
        target = cap + ws[i]
        if target >= sw:
            ub = sv - vs[i]
        else:
            k = bisect_right(pw, target, b, n + 1) - 1
            ub = pv[k] - vs[i] + ((target - pw[k]) * vs[k]) // ws[k]
        if ub <= best:
            fixed_v += vs[i]
            fixed_w += ws[i]
        else:
            kw_app(ws[i])
            kv_app(vs[i])

    if fixed_w > cap:
        return True, best, 0, None, None

    # Fix x_j = 0 for j >= b if UB(x_j = 1) <= best
    for j in range(b, n):
        rem_j = cap - ws[j]
        if rem_j < 0:
            continue
        k = bisect_right(pw, rem_j, 0, b + 1) - 1
        ub = vs[j] + pv[k] + ((rem_j - pw[k]) * vs[k]) // ws[k]
        if ub > best:
            kw_app(ws[j])
            kv_app(vs[j])

    return False, (best, fixed_v), cap - fixed_w, kept_w, kept_v


def _solve_case(items, cap):
    """Exact optimum for usable (w, v) pairs with 0 < w <= cap, v > 0."""
    n = len(items)
    if n == 0 or cap == 0:
        return 0
    if n == 1:
        return items[0][1]

    # Tiny-n fast path: exact ratio sort + direct B&B (avoids prefix/bisect overhead)
    if n <= 14:
        _sort_exact_ratio(items)
        ws = [p[0] for p in items]
        vs = [p[1] for p in items]
        _, ans = _bnb(ws, vs, cap, 0, 100000)
        return ans

    # Exact ratio sort
    _sort_exact_ratio(items)
    ws = [p[0] for p in items]
    vs = [p[1] for p in items]

    # Pass 1: reduced-cost variable fixing
    solved, info, rem_cap, kw, kv = _variable_fix(ws, vs, cap, 0)
    if solved:
        return info

    best, fixed_v = info
    if not kw or rem_cap == 0:
        return best if best >= fixed_v else fixed_v

    sum_kw = sum(kw)
    sum_kv = sum(kv)
    if sum_kw <= rem_cap:
        cand = fixed_v + sum_kv
        return cand if cand > best else best
    if fixed_v + sum_kv <= best:
        return best

    # Budgeted branch-and-bound on the reduced core
    sub_lb = best - fixed_v
    finished, new_sub_lb = _bnb(kw, kv, rem_cap, sub_lb, 2500)
    if finished:
        cand = fixed_v + new_sub_lb
        return cand if cand > best else best

    if new_sub_lb > sub_lb:
        best = fixed_v + new_sub_lb
        # Optional second variable-fixing pass if core is still sizable
        if len(kw) > 20:
            solved2, info2, rem_cap2, kw2, kv2 = _variable_fix(
                kw, kv, rem_cap, new_sub_lb
            )
            if solved2:
                cand = fixed_v + info2
                return cand if cand > best else best
            sub_best2, fixed_v2 = info2
            if fixed_v + sub_best2 > best:
                best = fixed_v + sub_best2
            fixed_v += fixed_v2
            rem_cap = rem_cap2
            kw = kw2
            kv = kv2
            if not kw or rem_cap == 0:
                return best if best >= fixed_v else fixed_v
            sum_kw = sum(kw)
            sum_kv = sum(kv)
            if sum_kw <= rem_cap:
                cand = fixed_v + sum_kv
                return cand if cand > best else best
            if fixed_v + sum_kv <= best:
                return best

    # Exact fallback on remaining core
    kept = list(zip(kw, kv))
    m = len(kept)
    cost_w = m * rem_cap
    cost_v = m * sum_kv
    cost_m = (1 << (m // 2 + 1)) if m <= 30 else None

    if cost_m is not None and cost_m <= cost_w and cost_m <= cost_v:
        sub_ans = _mitm(kept, rem_cap)
    elif cost_w <= cost_v:
        if cost_w <= 2_000_000:
            sub_ans = _dp_weight(kept, rem_cap)
        elif cost_v <= 2_000_000:
            sub_ans = _dp_value(kept, rem_cap, sum_kv)
        elif cost_m is not None:
            sub_ans = _mitm(kept, rem_cap)
        else:
            sub_ans = _pareto_fallback(kept, rem_cap)
    else:
        if cost_v <= 2_000_000:
            sub_ans = _dp_value(kept, rem_cap, sum_kv)
        elif cost_w <= 2_000_000:
            sub_ans = _dp_weight(kept, rem_cap)
        elif cost_m is not None:
            sub_ans = _mitm(kept, rem_cap)
        else:
            sub_ans = _pareto_fallback(kept, rem_cap)

    cand = fixed_v + sub_ans
    return cand if cand > best else best


def main():
    in_dir = "/input"
    out_dir = "/output"
    in_name = None
    for name in sorted(os.listdir(in_dir)):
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
    _bisect = bisect_right

    for _ in range(t):
        n = nums[idx]
        cap = nums[idx + 1]
        idx += 2
        end = idx + 2 * n
        if n == 0 or cap == 0:
            idx = end
            append("0")
            continue

        # Zero-slice fast path for tiny cases (n <= 12, any cap)
        if n <= 12:
            us = []
            uapp = us.append
            sw = 0
            sv = 0
            j = idx
            while j < end:
                w = nums[j]
                v = nums[j + 1]
                j += 2
                if w <= cap and v > 0:
                    uapp((w, v))
                    sw += w
                    sv += v
            idx = end
            if sw <= cap:
                append(str(sv))
                continue
            m = len(us)
            if m == 2:
                v0 = us[0][1]
                v1 = us[1][1]
                append(str(v0 if v0 >= v1 else v1))
                continue
            if m <= 6:
                subs = [(0, 0)]
                for w, v in us:
                    subs += [(pw + w, pv + v) for pw, pv in subs if pw + w <= cap]
                best = 0
                for _, pv in subs:
                    if pv > best:
                        best = pv
                append(str(best))
                continue
            half = m >> 1
            a = [(0, 0)]
            for w, v in us[:half]:
                a += [(pw + w, pv + v) for pw, pv in a if pw + w <= cap]
            b = [(0, 0)]
            for w, v in us[half:]:
                b += [(pw + w, pv + v) for pw, pv in b if pw + w <= cap]
            b.sort()
            bw = []
            bv = []
            best = -1
            for pw, pv in b:
                if pv > best:
                    bw.append(pw)
                    bv.append(pv)
                    best = pv
            ans = 0
            for pw, pv in a:
                tot = pv + bv[_bisect(bw, cap - pw) - 1]
                if tot > ans:
                    ans = tot
            append(str(ans))
            continue

        ws = nums[idx:end:2]
        vs = nums[idx + 1 : end : 2]
        idx = end

        # C-level fast path when all items fit
        if sum(ws) <= cap:
            append(str(sum(vs)))
            continue

        # Bucket-prune directly when capacity is small and item count is large
        if cap <= 500 and n > 4 * cap:
            buckets = [[] for _ in range(cap + 1)]
            for w, v in zip(ws, vs):
                if w <= cap and v > 0:
                    buckets[w].append(v)
            items = []
            sum_w = 0
            sum_v = 0
            it_app = items.append
            for w in range(1, cap + 1):
                b = buckets[w]
                if not b:
                    continue
                lim = cap // w
                if len(b) <= lim:
                    for v in b:
                        it_app((w, v))
                        sum_w += w
                        sum_v += v
                elif lim == 1:
                    mv = max(b)
                    it_app((w, mv))
                    sum_w += w
                    sum_v += mv
                else:
                    b.sort(reverse=True)
                    for v in b[:lim]:
                        it_app((w, v))
                        sum_w += w
                        sum_v += v
            if sum_w <= cap:
                append(str(sum_v))
            else:
                append(str(_solve_case(items, cap)))
            continue

        # Filter usable items (w <= cap and v > 0)
        items = []
        sum_w = 0
        sum_v = 0
        it_app = items.append
        for w, v in zip(ws, vs):
            if w <= cap and v > 0:
                it_app((w, v))
                sum_w += w
                sum_v += v
        if sum_w <= cap:
            append(str(sum_v))
        else:
            append(str(_solve_case(items, cap)))

    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, in_name[:-3] + ".out")
    with open(out_path, "wb") as fh:
        fh.write(("\n".join(out) + "\n").encode())
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
