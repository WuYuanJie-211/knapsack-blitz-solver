import os
import sys
from bisect import bisect_right
from collections import Counter
from itertools import accumulate, repeat
from operator import add, itemgetter


def dense_capacity(items, cap):
    # dp[c] = best value using total weight at most c. Wide tables relax
    # fastest as a list comprehension; narrow ones as a plain loop, where
    # per-item slice overhead would dominate.
    dp = [0] * (cap + 1)
    if cap < 256:
        for w, v in items:
            for c in range(cap, w - 1, -1):
                x = dp[c - w] + v
                if x > dp[c]:
                    dp[c] = x
        return dp[cap]
    items.sort()
    reach = 0
    for w, v in items:
        if w > cap:
            break
        reach += w
        top = cap if reach > cap else reach
        dp[w:top + 1] = [a if a >= b + v else b + v
                         for a, b in zip(dp[w:top + 1], dp)]
    # Entries past the reachable weight stay 0, so dp is not monotone;
    # the optimum is its maximum, not necessarily dp[cap].
    return max(dp)


def dense_value(items, total_v, cap):
    # dp[x] = lightest weight achieving value exactly x, capped at cap+1.
    inf = cap + 1
    dp = [inf] * (total_v + 1)
    dp[0] = 0
    if total_v < 256:
        for w, v in items:
            for x in range(total_v, v - 1, -1):
                y = dp[x - v] + w
                if y < dp[x]:
                    dp[x] = y
    else:
        items.sort(key=itemgetter(1))
        reach = 0
        for w, v in items:
            reach += v
            dp[v:reach + 1] = [a if a <= b + w else b + w
                               for a, b in zip(dp[v:reach + 1], dp)]
    if total_v < 4096:
        x = total_v
        while dp[x] > cap:
            x -= 1
        return x
    # Lightest weight for value >= x is non-decreasing in x; binary search it.
    suffix = list(accumulate(reversed(dp), min))
    suffix.reverse()
    return bisect_right(suffix, cap) - 1


def enumerate_half(items):
    ws = [0]
    vs = [0]
    for w, v in items:
        ws += list(map(add, ws, repeat(w)))
        vs += list(map(add, vs, repeat(v)))
    return ws, vs


def frontier_half(items, cap):
    # Pareto frontier of all subsets of one half: weights ascending,
    # values strictly ascending.
    ws, vs = enumerate_half(items)
    pw = []
    pv = []
    best = -1
    for w, v in sorted(zip(ws, vs)):
        if w > cap:
            break
        if v > best:
            pw.append(w)
            pv.append(v)
            best = v
    return pw, pv


def meet_in_middle(items, cap):
    half = len(items) // 2
    pw1, pv1 = frontier_half(items[:half], cap)
    pw2, pv2 = frontier_half(items[half:], cap)
    # pw1 ascends, so the room left for the second half only shrinks and
    # one pointer walk over pw2 pairs every frontier point optimally.
    j = len(pw2) - 1
    best = 0
    for w, v in zip(pw1, pv1):
        room = cap - w
        while pw2[j] > room:
            j -= 1
        cand = v + pv2[j]
        if cand > best:
            best = cand
    return best


def sparse_frontier(items, cap):
    # Exact Pareto-frontier DP; the fallback when neither dense axis nor
    # meet-in-the-middle is small. Frontier weights and values both ascend.
    fw = [0]
    fv = [0]
    for w, v in items:
        nw = []
        nv = []
        i = 0
        j = 0
        nf = len(fw)
        best = -1
        while i < nf or j < nf:
            if j < nf:
                sw = fw[j] + w
                if sw > cap:
                    j = nf
                    sw = None
            else:
                sw = None
            if sw is None and i >= nf:
                break
            if i < nf and (sw is None or fw[i] < sw):
                cw = fw[i]
                cv = fv[i]
                i += 1
            elif sw is not None and (i >= nf or sw < fw[i]):
                cw = sw
                cv = fv[j] + v
                j += 1
            else:
                # Same weight from both sides: keep the better value.
                cw = fw[i]
                a = fv[i]
                b = fv[j] + v
                cv = a if a >= b else b
                i += 1
                j += 1
            if cv > best:
                nw.append(cw)
                nv.append(cv)
                best = cv
        fw = nw
        fv = nv
    return fv[-1]


def compress_duplicates(items, cap):
    # Identical (weight, value) items collapse into binary-split bundles,
    # which can shrink the item count by orders of magnitude.
    counts = Counter(items)
    if len(counts) == len(items):
        return items
    out = []
    for (w, v), c in counts.items():
        k = 1
        while c:
            take = k if k < c else c
            if w * take <= cap:
                out.append((w * take, v * take))
            c -= take
            k <<= 1
    return out


def core_reduce(items, cap):
    # Reduced-cost fixing around the fractional (LP) knapsack optimum.
    # Items are ordered by value density; the LP solution takes a prefix
    # plus a fraction of the break item, whose density is the dual price.
    # Flipping any item whose reduced cost exceeds the LP-versus-greedy
    # gap cannot be part of an optimal solution, so such items are fixed
    # in or out and only the remaining core needs an exact solve. A wide
    # safety margin over float error keeps every fixing decision exact.
    # Returns (fixed_value, core_items, core_cap); core_items is None when
    # the greedy bound already matches the LP bound and is optimal.
    dec = [(v / w, w, v) for w, v in items]
    dec.sort(reverse=True)
    cum_w = list(accumulate([w for r, w, v in dec]))
    break_i = bisect_right(cum_w, cap)
    lam = dec[break_i][0]
    lp_w = cum_w[break_i - 1] if break_i else 0
    lp_v = sum(map(itemgetter(2), dec[:break_i]))
    lp_val = lp_v + lam * (cap - lp_w)
    greedy_w = 0
    greedy_v = 0
    for r, w, v in dec:
        if greedy_w + w <= cap:
            greedy_w += w
            greedy_v += v
    best_single = max(map(itemgetter(2), dec))
    lb = greedy_v if greedy_v > best_single else best_single
    gap = lp_val - lb
    margin = 1e-12 * (lp_val + 1.0)
    if gap < 1.0 - margin:
        return lb, None, 0
    threshold = gap + margin
    fixed_w = 0
    fixed_v = 0
    core = []
    append = core.append
    for r, w, v in dec[:break_i]:
        if v - lam * w > threshold:
            fixed_w += w
            fixed_v += v
        else:
            append((w, v))
    append(dec[break_i][1:])
    for r, w, v in dec[break_i + 1:]:
        if v - lam * w >= -threshold:
            append((w, v))
    return fixed_v, core, cap - fixed_w


def density_varies(items):
    # Cheap sample: with (near-)identical densities reduced-cost fixing
    # can fix nothing, so skip straight to DP for subset-sum shapes.
    n = len(items)
    step = n // 64 or 1
    lo = None
    hi = 0.0
    for w, v in items[::step]:
        r = v / w
        if r > hi:
            hi = r
        if lo is None or r < lo:
            lo = r
    return hi - lo > 1e-12 * hi


def solve_case(items, cap, total_w, total_v, depth=0):
    if total_w <= cap:
        return total_v
    n = len(items)
    if n == 0:
        return 0
    if n == 1:
        return items[0][1]
    if n >= 400:
        # Only pay for a full duplicate count when a sample shows repeats.
        sample = items[::n // 256 or 1]
        if len(set(sample)) < len(sample):
            items = compress_duplicates(items, cap)
            n = len(items)
            if n == 1:
                return items[0][1]
    width = cap if cap < total_w else total_w
    cap_cost = n * width
    val_cost = n * total_v
    dense_cost = cap_cost if cap_cost < val_cost else val_cost
    if depth < 3 and n >= 26 and dense_cost > 150000 \
            and density_varies(items):
        fixed_v, core, core_cap = core_reduce(items, cap)
        if core is None:
            return fixed_v
        if not core:
            return fixed_v
        if len(core) < n:
            cw = sum(map(itemgetter(0), core))
            cv = sum(map(itemgetter(1), core))
            return fixed_v + solve_case(core, core_cap, cw, cv, depth + 1)
    if n <= 34 and (1 << (n // 2 + 1)) * 24 < dense_cost:
        return meet_in_middle(items, cap)
    if dense_cost <= 6000000:
        if cap_cost <= val_cost:
            return dense_capacity(items, width)
        return dense_value(items, total_v, cap)
    if n <= 40:
        return meet_in_middle(items, cap)
    return sparse_frontier(items, cap)


def solve_data(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out = []
    append = out.append
    for _ in range(t):
        if pos + 1 >= len(nums):
            break
        n = nums[pos]
        cap = nums[pos + 1]
        pos += 2
        end = pos + 2 * n
        if cap <= 0 or n <= 0:
            append("0")
            pos = end
            continue
        ws = nums[pos:end:2]
        vs = nums[pos + 1:end:2]
        pos = end
        total_w = sum(ws)
        total_v = sum(vs)
        if total_w <= cap:
            append(str(total_v))
            continue
        items = [(w, v) for w, v in zip(ws, vs) if w <= cap and v > 0]
        tw = sum(map(itemgetter(0), items))
        tv = sum(map(itemgetter(1), items))
        append(str(solve_case(items, cap, tw, tv)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    try:
        names = [name for name in os.listdir("/input")
                 if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in sorted(names):
            with open(os.path.join("/input", name), "rb") as fh:
                result = solve_data(fh.read())
            path = os.path.join("/output", name[:-3] + ".out")
            with open(path, "w") as fh:
                fh.write(result)
            os.chmod(path, 0o644)
        return
    data = sys.stdin.buffer.read()
    if data:
        sys.stdout.write(solve_data(data))


if __name__ == "__main__":
    main()
