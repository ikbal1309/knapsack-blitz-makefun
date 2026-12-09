import heapq
import os
import sys
from itertools import repeat
from operator import add, truediv


def _exact_ratio_sort(ws, vs):
    """Sort items in exact non-increasing order of value / weight."""
    # Sort (ratio, w, v) tuples in C without a Python key callback
    ranked = list(zip(map(truediv, vs, ws), ws, vs))
    ranked.sort(reverse=True)
    sw = [t[1] for t in ranked]
    sv = [t[2] for t in ranked]
    # Verify exact order with cross-multiplication; insertion-fix any float64 ties
    n = len(sw)
    for i in range(1, n):
        wi = sw[i]
        vi = sv[i]
        if vi * sw[i - 1] > sv[i - 1] * wi:
            j = i - 1
            while j >= 0 and vi * sw[j] > sv[j] * wi:
                sw[j + 1] = sw[j]
                sv[j + 1] = sv[j]
                j -= 1
            sw[j + 1] = wi
            sv[j + 1] = vi
    return sw, sv


def _bucket_prune_weights(ws, vs, W):
    """For small W and many items, keep at most W // w highest-value items per weight w."""
    half = W >> 1
    buckets = [[] for _ in range(half + 1)]
    heavy = [0] * (W + 1)
    for w, v in zip(ws, vs):
        if w > half:
            if v > heavy[w]:
                heavy[w] = v
        else:
            buckets[w].append(v)

    nws = []
    nvs = []
    app_w = nws.append
    app_v = nvs.append
    total_w = 0
    total_v = 0
    nlargest = heapq.nlargest

    for w in range(1, half + 1):
        b = buckets[w]
        if not b:
            continue
        cap = W // w
        if len(b) > cap:
            b = nlargest(cap, b)
        for v in b:
            app_w(w)
            app_v(v)
            total_w += w
            total_v += v

    for w in range(half + 1, W + 1):
        v = heavy[w]
        if v:
            app_w(w)
            app_v(v)
            total_w += w
            total_v += v

    return nws, nvs, total_w, total_v


def _bucket_prune_values(ws, vs, W, max_v):
    """For small max value, within each value class keep only the lightest prefix summing <= W."""
    buckets = [[] for _ in range(max_v + 1)]
    for w, v in zip(ws, vs):
        buckets[v].append(w)

    nws = []
    nvs = []
    app_w = nws.append
    app_v = nvs.append
    total_w = 0
    total_v = 0

    for v in range(1, max_v + 1):
        b = buckets[v]
        if not b:
            continue
        if len(b) > 1:
            b.sort()
        s = 0
        for w in b:
            s += w
            if s > W:
                break
            app_w(w)
            app_v(v)
            total_w += w
            total_v += v

    return nws, nvs, total_w, total_v


def _pareto_half(ws, vs, W):
    """Build Pareto-optimal (weight, value) lists for all subsets of (ws, vs) with weight <= W."""
    pw = [0]
    pv = [0]
    for w, v in zip(ws, vs):
        nw = []
        nv = []
        app_w = nw.append
        app_v = nv.append
        m = len(pw)
        i = 0
        j = 0
        best_v = -1
        while i < m and j < m:
            wj = pw[j] + w
            if wj > W:
                break
            wi = pw[i]
            if wi < wj:
                vi = pv[i]
                if vi > best_v:
                    app_w(wi)
                    app_v(vi)
                    best_v = vi
                i += 1
            elif wj < wi:
                vj = pv[j] + v
                if vj > best_v:
                    app_w(wj)
                    app_v(vj)
                    best_v = vj
                j += 1
            else:
                vi = pv[i]
                vj = pv[j] + v
                vv = vi if vi >= vj else vj
                if vv > best_v:
                    app_w(wi)
                    app_v(vv)
                    best_v = vv
                i += 1
                j += 1
        while i < m:
            vi = pv[i]
            if vi > best_v:
                app_w(pw[i])
                app_v(vi)
                best_v = vi
            i += 1
        while j < m:
            wj = pw[j] + w
            if wj > W:
                break
            vj = pv[j] + v
            if vj > best_v:
                app_w(wj)
                app_v(vj)
                best_v = vj
            j += 1
        pw = nw
        pv = nv
    return pw, pv


def _solve_mitm(ws, vs, W):
    """Exact Meet-in-the-Middle solver using Pareto-pruned halves and two-pointer merge."""
    mid = len(ws) >> 1
    lw, lv = _pareto_half(ws[:mid], vs[:mid], W)
    rw, rv = _pareto_half(ws[mid:], vs[mid:], W)
    best = 0
    j = len(rw) - 1
    for i in range(len(lw)):
        rem = W - lw[i]
        while j >= 0 and rw[j] > rem:
            j -= 1
        if j < 0:
            break
        cand = lv[i] + rv[j]
        if cand > best:
            best = cand
    return best


def _dp_capacity(ws, vs, W):
    """Exact 0/1 knapsack DP over capacities using C-level slice map(max, ...)."""
    n = len(ws)
    suf = [0] * n
    s = 0
    for i in range(n - 1, -1, -1):
        suf[i] = s
        s += ws[i]

    dp = [0] * (W + 1)
    w1 = W + 1
    for i in range(n):
        w = ws[i]
        v = vs[i]
        lo = W - suf[i]
        if lo < w:
            lo = w
        if lo <= W:
            dp[lo:] = map(max, dp[lo:], map(add, dp[lo - w : w1 - w], repeat(v)))
    return dp[W]


def _dp_value(ws, vs, W, v_cap):
    """Exact 0/1 knapsack DP over values using C-level slice map(min, ...)."""
    inf = W + 1
    dp = [0] + [inf] * v_cap
    cur_max = 0
    for w, v in zip(ws, vs):
        hi = cur_max + v
        if hi > v_cap:
            hi = v_cap
        if hi >= v:
            dp[v : hi + 1] = map(min, dp[v : hi + 1], map(add, dp[: hi - v + 1], repeat(w)))
            cur_max = hi
    for val in range(cur_max, -1, -1):
        if dp[val] <= W:
            return val
    return 0


def _bnb_budgeted(ws, vs, W, best, budget):
    """Iterative DFS branch-and-bound with exact Dantzig upper bound and node cap.
    Returns (best_value, finished_exact).
    """
    n = len(ws)
    # Precompute suffix weights and suffix values for O(1) all-fit checks
    suf_w = [0] * (n + 1)
    suf_v = [0] * (n + 1)
    sw = 0
    sv = 0
    for i in range(n - 1, -1, -1):
        sw += ws[i]
        sv += vs[i]
        suf_w[i] = sw
        suf_v[i] = sv

    stack = [(0, W, 0)]
    pop = stack.pop
    push = stack.append
    nodes = 0

    while stack:
        idx, rem, cur = pop()
        if idx == n:
            if cur > best:
                best = cur
            continue
        if rem >= suf_w[idx]:
            cand = cur + suf_v[idx]
            if cand > best:
                best = cand
            continue
        if cur + suf_v[idx] <= best:
            continue
        # Quick O(1) linear upper bound
        if cur + (rem * vs[idx]) // ws[idx] <= best:
            continue

        nodes += 1
        if nodes > budget:
            return best, False

        # Tighter Dantzig fractional bound + free greedy primal check
        r = rem
        v_acc = cur
        k = idx
        while k < n and ws[k] <= r:
            r -= ws[k]
            v_acc += vs[k]
            k += 1
        if v_acc > best:
            best = v_acc
        if k == n or r == 0:
            continue
        if v_acc + (r * vs[k]) // ws[k] <= best:
            continue

        # Branch: push skip first so take is explored first
        wi = ws[idx]
        vi = vs[idx]
        nxt = idx + 1
        push((nxt, rem, cur))
        if wi <= rem:
            push((nxt, rem - wi, cur + vi))

    return best, True


def _solve_case(nums, pos, n_raw, W):
    if n_raw == 0 or W == 0:
        return 0

    end = pos + (n_raw << 1)
    raw_ws = nums[pos:end:2]
    raw_vs = nums[pos + 1 : end : 2]

    # (a) Fast C-level all-fit path
    if sum(raw_ws) <= W:
        return sum(raw_vs)

    # (b) Filter usable items (w <= W and v > 0) once
    ws = []
    vs = []
    app_w = ws.append
    app_v = vs.append
    total_w = 0
    total_v = 0
    max_v = 0
    for w, v in zip(raw_ws, raw_vs):
        if w <= W and v > 0:
            app_w(w)
            app_v(v)
            total_w += w
            total_v += v
            if v > max_v:
                max_v = v

    n = len(ws)
    if n == 0:
        return 0
    if total_w <= W:
        return total_v

    # (c) Tiny-case fast paths
    if n == 1:
        return vs[0]
    if n == 2:
        return vs[0] if vs[0] >= vs[1] else vs[1]
    if n == 3:
        w0, w1, w2 = ws
        v0, v1, v2 = vs
        best = max_v
        if w0 + w1 <= W and v0 + v1 > best:
            best = v0 + v1
        if w0 + w2 <= W and v0 + v2 > best:
            best = v0 + v2
        if w1 + w2 <= W and v1 + v2 > best:
            best = v1 + v2
        return best

    # Bucket-prune by weight class only when n > W (dense weight collisions)
    if W <= 4096 and n > W and n > 64:
        ws, vs, total_w, total_v = _bucket_prune_weights(ws, vs, W)
        n = len(ws)
        if total_w <= W:
            return total_v

    # For very small n (4..12), tiny B&B or tiny MITM without heavy setup
    if n <= 12:
        ws, vs = _exact_ratio_sort(ws, vs)
        # Quick greedy lower bound
        rem = W
        lb = 0
        for w, v in zip(ws, vs):
            if w <= rem:
                rem -= w
                lb += v
        if max_v > lb:
            lb = max_v
        best, done = _bnb_budgeted(ws, vs, W, lb, 250)
        if done:
            return best
        return _solve_mitm(ws, vs, W)

    # (d) Exact ratio sort + Dantzig LP bound + greedy lower bound + variable fixing
    ws, vs = _exact_ratio_sort(ws, vs)

    # Find break item b
    rem_b = W
    val_b = 0
    b = 0
    while b < n and ws[b] <= rem_b:
        rem_b -= ws[b]
        val_b += vs[b]
        b += 1

    if b == n:
        return val_b

    wb = ws[b]
    vb = vs[b]
    ub = val_b + (rem_b * vb) // wb

    # Greedy primal lower bound: continue packing after break item
    g_rem = rem_b
    lb = val_b
    for i in range(b + 1, n):
        wi = ws[i]
        if wi <= g_rem:
            g_rem -= wi
            lb += vs[i]
            if g_rem == 0:
                break
    if max_v > lb:
        lb = max_v
    if lb >= ub:
        return lb

    # Variable fixing using exact reduced costs from break ratio vb / wb
    fixed_v = 0
    w_rem = W
    fws = []
    fvs = []
    f_app_w = fws.append
    f_app_v = fvs.append
    f_total_w = 0
    f_total_v = 0
    f_max_v = 0

    for i in range(b):
        wi = ws[i]
        vi = vs[i]
        # Upper bound if x_i = 0
        if (val_b - vi) + ((rem_b + wi) * vb) // wb <= lb:
            fixed_v += vi
            w_rem -= wi
        else:
            f_app_w(wi)
            f_app_v(vi)
            f_total_w += wi
            f_total_v += vi
            if vi > f_max_v:
                f_max_v = vi

    for i in range(b, n):
        wi = ws[i]
        vi = vs[i]
        # Upper bound if x_i = 1
        if wi <= w_rem and (val_b + vi) + ((rem_b - wi) * vb) // wb > lb:
            f_app_w(wi)
            f_app_v(vi)
            f_total_w += wi
            f_total_v += vi
            if vi > f_max_v:
                f_max_v = vi

    fn = len(fws)
    if fn == 0 or w_rem == 0:
        return lb if lb >= fixed_v else fixed_v
    if f_total_w <= w_rem:
        cand = fixed_v + f_total_v
        return cand if cand >= lb else lb

    # (e) Budgeted branch-and-bound on the reduced problem
    target_lb = lb - fixed_v
    if target_lb < 0:
        target_lb = 0
    budget = 3000 if fn > 30 else 1500
    best_rem, done = _bnb_budgeted(fws, fvs, w_rem, target_lb, budget)
    best_total = fixed_v + best_rem
    if best_total > lb:
        lb = best_total
    if done:
        return lb

    # Exact fallback selection based on cheapest bound
    ub_rem = ub - fixed_v
    v_cap = f_total_v if f_total_v < ub_rem else ub_rem

    # Optional value-class pruning if max value is tiny and fn is large
    if f_max_v <= 64 and fn > 40 and fn * v_cap <= 2_500_000 and fn * w_rem > fn * v_cap:
        fws, fvs, f_total_w, f_total_v = _bucket_prune_values(fws, fvs, w_rem, f_max_v)
        fn = len(fws)
        if f_total_w <= w_rem:
            cand = fixed_v + f_total_v
            return cand if cand >= lb else lb
        v_cap = f_total_v if f_total_v < ub_rem else ub_rem

    mitm_cost = (1 << ((fn + 1) >> 1)) * 12 if fn <= 30 else 10**18
    cap_cost = fn * w_rem if (w_rem <= 200_000 and fn * w_rem <= 2_500_000) else 10**18
    val_cost = fn * v_cap if (v_cap <= 200_000 and fn * v_cap <= 2_500_000) else 10**18

    if mitm_cost <= cap_cost and mitm_cost <= val_cost:
        ans = fixed_v + _solve_mitm(fws, fvs, w_rem)
    elif cap_cost <= val_cost:
        ans = fixed_v + _dp_capacity(fws, fvs, w_rem)
    elif val_cost < 10**18:
        ans = fixed_v + _dp_value(fws, fvs, w_rem, v_cap)
    else:
        # Pareto frontier fallback
        _, pv = _pareto_half(fws, fvs, w_rem)
        ans = fixed_v + pv[-1]

    return ans if ans >= lb else lb


def main():
    if len(sys.argv) == 3:
        in_path = sys.argv[1]
        out_path = sys.argv[2]
    else:
        in_dir = "/input"
        out_dir = "/output"
        in_path = None
        out_path = None
        for name in os.listdir(in_dir):
            if name.endswith(".in"):
                in_path = f"{in_dir}/{name}"
                out_path = f"{out_dir}/{name[:-3]}.out"
                break
        if in_path is None:
            return

    with open(in_path, "rb") as f:
        nums = list(map(int, f.read().split()))

    t = nums[0]
    pos = 1
    out = []
    app = out.append
    solve = _solve_case
    for _ in range(t):
        n = nums[pos]
        W = nums[pos + 1]
        pos += 2
        app(str(solve(nums, pos, n, W)))
        pos += n << 1

    with open(out_path, "wb") as f:
        f.write(("\n".join(out) + "\n").encode("ascii"))


if __name__ == "__main__":
    main()
