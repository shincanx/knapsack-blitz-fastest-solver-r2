import os
from bisect import bisect_right

INF = 1 << 62


def _subsets_pruned(items, W):
    """All Pareto-optimal (weight, value) subset sums, weight-sorted.

    Dominated subsets (another subset no heavier and no less valuable)
    can never take part in an optimum, so they are dropped as we go.
    """
    out = [(0, 0)]
    for wi, vi in items:
        cand = [(w + wi, v + vi) for w, v in out if w + wi <= W]
        merged = []
        ap = merged.append
        i = j = 0
        lo, lc = len(out), len(cand)
        while i < lo and j < lc:
            if out[i][0] <= cand[j][0]:
                ap(out[i])
                i += 1
            else:
                ap(cand[j])
                j += 1
        if i < lo:
            merged += out[i:]
        if j < lc:
            merged += cand[j:]
        pruned = []
        best = -1
        for w, v in merged:
            if v > best:
                if pruned and pruned[-1][0] == w:
                    pruned[-1] = (w, v)
                else:
                    pruned.append((w, v))
                best = v
        out = pruned
    return out


def _mitm(ws, vs, W):
    n = len(ws)
    h = n // 2
    left = _subsets_pruned(list(zip(ws[:h], vs[:h])), W)
    right = _subsets_pruned(list(zip(ws[h:], vs[h:])), W)
    rw = [w for w, _ in right]
    rv = [v for _, v in right]
    ans = 0
    for w, v in left:
        if w > W:
            continue
        i = bisect_right(rw, W - w) - 1
        if i >= 0:
            t = v + rv[i]
            if t > ans:
                ans = t
    return ans


def _dp_cap_map(dp, ws, vs, W, start):
    """Capacity DP with C-speed map/max slice updates, from item start."""
    for wi, vi in zip(ws[start:], vs[start:]):
        dp[wi:] = list(map(max, dp[wi:], map(vi.__add__, dp[:W + 1 - wi])))
    return dp[W]


def _frontier_dp(ws, vs, W):
    """Pareto-frontier DP over items, switching to capacity DP if the
    frontier grows past the point where the array DP is cheaper.

    The frontier holds, weight-sorted, every (weight, value) pair no
    other pair beats. Its size is small on ordinary data, which makes
    this far faster than an array DP; on adversarial data it hands
    over to the array DP instead of blowing up.
    """
    pairs = [(0, 0)]
    n = len(ws)
    thresh = 48 if W < 192 else W // 4
    for idx in range(n):
        wi = ws[idx]
        vi = vs[idx]
        cand = [(w + wi, v + vi) for w, v in pairs if w + wi <= W]
        merged = []
        ap = merged.append
        i = j = 0
        lp, lc = len(pairs), len(cand)
        while i < lp and j < lc:
            if pairs[i][0] <= cand[j][0]:
                ap(pairs[i])
                i += 1
            else:
                ap(cand[j])
                j += 1
        if i < lp:
            merged += pairs[i:]
        if j < lc:
            merged += cand[j:]
        pruned = []
        best = -1
        for w, v in merged:
            if v > best:
                if pruned and pruned[-1][0] == w:
                    pruned[-1] = (w, v)
                else:
                    pruned.append((w, v))
                best = v
        pairs = pruned
        if len(pairs) > thresh and idx + 1 < n and W + 1 <= 4_000_000:
            dp = [0] * (W + 1)
            for k in range(len(pairs)):
                w, v = pairs[k]
                nxt = pairs[k + 1][0] if k + 1 < len(pairs) else W + 1
                dp[w:nxt] = [v] * (nxt - w)
            return _dp_cap_map(dp, ws, vs, W, idx + 1)
    return pairs[-1][1]


def _dp_val(ws, vs, V, W):
    """DP over value: dp[v] = min weight achieving value v."""
    dp = [INF] * (V + 1)
    dp[0] = 0
    for wi, vi in zip(ws, vs):
        dp[vi:] = list(map(min, dp[vi:], map(wi.__add__, dp[:V + 1 - vi])))
    for v in range(V, -1, -1):
        if dp[v] <= W:
            return v
    return 0


def _dp_val_grouped(ws, vs, V, W):
    """Value DP grouped by value, with a divide-and-conquer optimisation.

    Items sharing a value v0 form one class; taking k of them costs the
    sum of the k lightest weights, a convex prefix P. For each residue
    mod v0 the update is a min-plus convolution with convex P, whose
    cost matrix is Monge, so the argmin over the source index is
    monotone and divide-and-conquer applies. Used only when values
    take few distinct small values and V is modest.
    """
    classes = {}
    for wi, vi in zip(ws, vs):
        if vi in classes:
            classes[vi].append(wi)
        else:
            classes[vi] = [wi]
    dp = [INF] * (V + 1)
    dp[0] = 0
    for v0, weights in classes.items():
        weights.sort()
        P = [0]
        s = 0
        for w in weights:
            s += w
            P.append(s)
        c = len(weights)
        ndp = [INF] * (V + 1)
        for r in range(v0):
            m_max = (V - r) // v0
            if m_max < 0:
                continue
            A = dp[r::v0]
            B = [INF] * (m_max + 1)

            def solve(lo, hi, jlo, jhi):
                if lo > hi:
                    return
                mid = (lo + hi) // 2
                js = jlo if jlo > mid - c else mid - c
                je = jhi if jhi < mid else mid
                best = INF
                bestj = js
                for j in range(js, je + 1):
                    a = A[j]
                    if a != INF:
                        t = a + P[mid - j]
                        if t < best:
                            best = t
                            bestj = j
                B[mid] = best
                solve(lo, mid - 1, jlo, bestj)
                solve(mid + 1, hi, bestj, jhi)

            solve(0, m_max, 0, m_max)
            ndp[r::v0] = B
        dp = ndp
    for v in range(V, -1, -1):
        if dp[v] <= W:
            return v
    return 0


def _frontier(ws, vs, W):
    """Exact Pareto-frontier fallback (always correct, no bound needed)."""
    pairs = _subsets_pruned(list(zip(ws, vs)), W)
    return pairs[-1][1]


def _reduce_by_weight(ws, vs, W):
    """Exact reduction for the capacity branch: for a fixed weight w,
    an optimum takes the highest-value items of that weight, and at
    most W // w of them can fit. Drops the rest (a big win when many
    items share few distinct weights)."""
    pairs = sorted(zip(ws, vs), key=lambda p: (p[0], -p[1]))
    out_w = []
    out_v = []
    cur_w = None
    kept = 0
    limit = 0
    for w, v in pairs:
        if w != cur_w:
            cur_w = w
            kept = 0
            limit = W // w
        if kept < limit:
            out_w.append(w)
            out_v.append(v)
            kept += 1
    return out_w, out_v


def solve_case(ws, vs, W):
    n = len(ws)
    if n == 0 or W == 0:
        return 0
    tot_w = sum(ws)
    tot_v = sum(vs)
    if tot_w <= W:
        return tot_v
    cap_cost = n * (W + 1)
    val_cost = n * (tot_v + 1)
    best_cost = cap_cost
    method = 0  # 0 cap/frontier, 1 val, 2 mitm
    if val_cost < best_cost:
        best_cost = val_cost
        method = 1
    if n <= 30:
        mitm_cost = 1 << (n // 2 + 1)
        if mitm_cost < best_cost:
            method = 2
    if method == 0 and cap_cost <= 4_000_000:
        if n > 1000 and W <= 5000:
            ws, vs = _reduce_by_weight(ws, vs, W)
        return _frontier_dp(ws, vs, W)
    if method == 1 and val_cost <= 4_000_000:
        distinct = set(vs)
        if (len(distinct) <= 8 and max(distinct) <= 64
                and 1000 <= tot_v <= 20000 and n >= 100):
            return _dp_val_grouped(ws, vs, tot_v, W)
        return _dp_val(ws, vs, tot_v, W)
    if method == 2:
        return _mitm(ws, vs, W)
    # fall back to the cheapest feasible DP, else frontier
    if cap_cost <= 4_000_000 and (val_cost > 4_000_000 or cap_cost <= val_cost):
        return _frontier_dp(ws, vs, W)
    if val_cost <= 4_000_000:
        return _dp_val(ws, vs, tot_v, W)
    if n <= 30:
        return _mitm(ws, vs, W)
    return _frontier(ws, vs, W)


def main():
    # The sandbox mounts the test at /input and takes answers from
    # /output; the process driver (and any stand-in) names those same
    # mounts through MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR instead.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    t = nums[0]
    pos = 1
    out = []
    append = out.append
    for _ in range(t):
        n = nums[pos]
        W = nums[pos + 1]
        pos += 2
        ws = []
        vs = []
        wapp = ws.append
        vapp = vs.append
        for _ in range(n):
            w = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if w <= W and v > 0:
                wapp(w)
                vapp(v)
        append(str(solve_case(ws, vs, W)))
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    out_name = os.path.basename(name)[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as f:
        f.write(("\n".join(out) + "\n").encode())


main()
