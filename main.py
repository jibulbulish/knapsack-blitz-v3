"""Exact 0/1 knapsack solver (Python 3.13, standard library only).

Reads a batch from /input/<id>.in, writes one answer line per case to
/output/<id>.out.  Every answer is the exact optimal total value.

Methods (chosen per case by estimated cost):
  * all-fit shortcut: every usable item fits -> sum of values.
  * SWAR packed DP over capacity: the dp array (one lane per capacity,
    holding the best value) is packed into a single Python int; each item
    is one shift, one add and one per-lane max, all done by big-int ops.
  * SWAR packed DP over values: dp[x] = minimum weight for value x,
    packed the same way, per-lane min instead of max.
  * Meet in the middle for n <= 34.
  * Pareto-frontier DP as a slow-but-correct fallback (unreachable under
    the competition's per-case bounds, kept as a safety net).

Reductions applied before solving:
  * drop items heavier than W and items of value 0;
  * group by equal weight (keep the floor(W/w) best values) and by equal
    value (keep the floor(total_v/v) lightest weights);
  * LP pegging (exact integer arithmetic): items whose reduced cost
    proves they are in every / in no optimal solution are fixed in / out,
    using the fractional-knapsack bound.  Only exact bounds are used, so
    fixing never changes the optimum.

v3 vs v2 (same solver, less overhead):
  * pegging rewritten: density sort without a per-item lambda, prefix
    sums replaced by an early-stopping scan (only the fractional break
    item is needed), totals maintained incrementally instead of
    re-summed, one cross-multiplication per item in the fixing loop.
  * per-case dispatch split by size: small cases take the direct
    index-comprehension path, large cases the C-speed slice path.
  * two fewer imports (itertools, operator): import cost does not net
    out against the null-entry control, and nothing in the hot path
    needs them any more.

v3-rev1 vs v3 (same solver, same answers, less overhead):
  * group_by_weight: top-k per weight via heapq.nlargest when k is
    small vs the bucket (f08 ~2x faster there), full sort otherwise;
    heapq is imported lazily so only grouping runs pay for it.
  * solve2 takes grouped=True from main()'s grouping path, so the
    idempotent weight-grouping pass is not run twice (f08).
  * method-cost arithmetic inlined into solve2 (no _costs() call).
  * solve_case filters with a comprehension, then totals in one pass.
  * main()'s all-fit check sums the weights first (weights >= 1, so
    tw <= W already implies every item fits) and drops the max() pass.
"""

import os
import sys
from bisect import bisect_right

INF = float('inf')

# Cached SWAR constants, keyed by (lanes, B): (ones, hi, mask, lane_mask).
# The same (W, B) recurs across the many small cases of a batch.
_CC = {}


def _cc(lanes, B):
    c = _CC.get((lanes, B))
    if c is None:
        m = (1 << B) - 1
        o = ((1 << (lanes * B)) - 1) // m
        c = (o, o << (B - 1), (1 << (lanes * B)) - 1, m)
        _CC[(lanes, B)] = c
    return c


def dp_cap(it, W, tv):
    B = tv.bit_length() + 1
    ones, hi, mask, lm = _cc(W + 1, B)
    dp = 0
    b1 = B - 1
    for w, v in it:
        cand = ((dp + v * ones) << (w * B)) & mask
        d = (dp + hi) - cand
        g = d & hi
        s = g - (g >> b1)
        dp = cand + (d & s)
    return (dp >> (W * B)) & lm


def dp_val(it, tv, tw, W):
    K = tw.bit_length()
    B = K + 3
    ones, hi, mask, lm = _cc(tv + 1, B)
    inf = 1 << K
    dp = (inf * ones) ^ inf
    b1 = B - 1
    li = {}
    for w, v in it:
        l = li.get(v)
        if l is None:
            l = inf * (((1 << (v * B)) - 1) // lm)
            li[v] = l
        ad = (((dp + w * ones) << (v * B)) & mask) | l
        d = (ad + hi) - dp
        g = d & hi
        s = g - (g >> b1)
        dp = ad - (d & s)
    wc = W if W < tw else tw
    ok = ((wc * ones + hi) - dp) & hi
    return ((ok >> b1).bit_length() - 1) // B


def mitm(it, W):
    n = len(it)
    h = n // 2
    lw = [0]
    lv = [0]
    for w, v in it[:h]:
        lw += [x + w for x in lw]
        lv += [x + v for x in lv]
    pairs = sorted(zip(lw, lv))
    fw = []
    fv = []
    best = -1
    for a, b in pairs:
        if a > W:
            break
        if b > best:
            best = b
            fw.append(a)
            fv.append(b)
    rw = [0]
    rv = [0]
    for w, v in it[h:]:
        rw += [x + w for x in rw]
        rv += [x + v for x in rv]
    ans = 0
    br = bisect_right
    for a, b in zip(rw, rv):
        if a > W:
            continue
        i = br(fw, W - a) - 1
        if i >= 0:
            t = b + fv[i]
            if t > ans:
                ans = t
    return ans


def frontier(it, W):
    fr = [(0, 0)]
    for w, v in it:
        new = [(a + w, b + v) for (a, b) in fr if a + w <= W]
        if not new:
            continue
        merged = sorted(fr + new)
        out = []
        best = -1
        for a, b in merged:
            if b > best:
                best = b
                out.append((a, b))
        fr = out
    return fr[-1][1] if fr else 0


def group_by_weight(it, W):
    if W <= 20000:
        bk = [[] for _ in range(W + 1)]
        for w, v in it:
            if w <= W and v:
                bk[w].append(v)
        out = []
        tw = 0
        tv = 0
        for w in range(1, W + 1):
            vs = bk[w]
            if vs:
                k = W // w
                if len(vs) > k:
                    if k * 4 <= len(vs):
                        # Small k, large bucket: top-k selection beats a
                        # full sort (f08: ~2x faster here).  Lazy import:
                        # only runs that group pay the heapq import.
                        from heapq import nlargest
                        vs = nlargest(k, vs)
                    else:
                        vs.sort(reverse=True)
                        del vs[k:]
                out += [(w, v) for v in vs]
                tw += w * len(vs)
                tv += sum(vs)
        return out, tw, tv
    by = {}
    for w, v in it:
        if w <= W and v:
            d = by.get(w)
            if d is None:
                by[w] = [v]
            else:
                d.append(v)
    out = []
    tw = 0
    tv = 0
    for w, vs in by.items():
        k = W // w
        if len(vs) > k:
            vs.sort(reverse=True)
            vs = vs[:k]
        out += [(w, v) for v in vs]
        tw += w * len(vs)
        tv += sum(vs)
    return out, tw, tv


def group_by_value(it, tv):
    by = {}
    for w, v in it:
        d = by.get(v)
        if d is None:
            by[v] = [w]
        else:
            d.append(w)
    out = []
    tw = 0
    tv2 = 0
    for v, ws in by.items():
        k = tv // v
        if len(ws) > k:
            ws.sort()
            ws = ws[:k]
        out += [(w, v) for w in ws]
        tw += sum(ws)
        tv2 += v * len(ws)
    return out, tw, tv2


def peg_fix(it, W, tw, tv):
    cur = list(it)
    cap = W
    off = 0
    ctw = tw
    ctv = tv
    for _ in range(2):
        n = len(cur)
        if n < 20:
            break
        if cap <= 0:
            return [], cap, off, 0, 0
        if ctw <= cap:
            return [], cap, off + ctv, 0, 0
        dens = [v / w for w, v in cur]
        idx = sorted(range(n), key=dens.__getitem__, reverse=True)
        srt = [cur[i] for i in idx]
        # Verify the density order exactly (adjacent cross-multiplication);
        # repair the rare float mis-ordering with bubble passes.
        for _pass in range(6):
            sw = False
            for i in range(n - 1):
                a = srt[i]
                b = srt[i + 1]
                if a[1] * b[0] < b[1] * a[0]:
                    srt[i] = b
                    srt[i + 1] = a
                    sw = True
            if not sw:
                break
        else:
            from functools import cmp_to_key
            srt = sorted(srt, key=cmp_to_key(lambda a, b: b[1] * a[0] - a[1] * b[0]))
        # Fractional-knapsack break item: scan prefix sums, stop at cap.
        s = 0
        sv = 0
        k = 0
        for w, v in srt:
            if s + w > cap:
                break
            s += w
            sv += v
            k += 1
        if k >= n:
            return [], cap, off + ctv, 0, 0
        wb, vb = srt[k]
        rem = cap - s
        # Lower bound: fractional prefix, density-greedy continuation,
        # best single item.
        lb = sv
        g = sv
        r = rem
        for i in range(k + 1, n):
            wi, vi = srt[i]
            if wi <= r:
                r -= wi
                g += vi
        if g > lb:
            lb = g
        mv = 0
        for _, vi in srt:
            if vi > mv:
                mv = vi
        if mv > lb:
            lb = mv
        gap = sv * wb + rem * vb - lb * wb
        if gap < 0:
            break
        fw = 0
        fv = 0
        ow = 0
        ov = 0
        core = []
        ch = False
        for w, v in srt:
            d = w * vb - v * wb
            if d > gap:
                ch = True
                ow += w
                ov += v
                continue
            if d < -gap:
                ch = True
                fw += w
                fv += v
                continue
            core.append((w, v))
        if not ch:
            break
        off += fv
        cap -= fw
        ctw = ctw - fw - ow
        ctv = ctv - fv - ov
        cur = core
        if not cur:
            return [], cap, off, 0, 0
    return cur, cap, off, ctw, ctv


def solve2(it, W, tw, tv, grouped=False):
    if tw <= W:
        return tv
    n = len(it)
    # Skip the weight-grouping pass when the caller already grouped
    # (grouping is idempotent, so re-running it only costs time).
    if not grouped and n > 3 * W and W <= 100000:
        it, tw, tv = group_by_weight(it, W)
        n = len(it)
        if tw <= W:
            return tv
    if n > 3 * tv and tv <= 100000:
        it, tw, tv = group_by_value(it, tv)
        n = len(it)
        if tw <= W:
            return tv
    off = 0
    if n >= 20:
        core, cap, off, tw, tv = peg_fix(it, W, tw, tv)
        it = core
        W = cap
        if not it:
            return off
        n = len(it)
        if tw <= W:
            return off + tv
    # Method choice, inlined here (was a _costs() call): same arithmetic,
    # one fewer call per case, which matters on the 1.500 tiny cases.
    bc = tv.bit_length() + 1
    cb = (W + 1) * bc
    cc = n * cb / 30.0 if cb <= 4000000 else INF
    bv = tw.bit_length() + 3
    vb = (tv + 1) * bv
    vc = n * vb / 30.0 if vb <= 4000000 else INF
    mc = (1 << (n // 2 + 1)) * 30.0 if n <= 34 else INF
    if cc <= vc and cc <= mc and cc < INF:
        return off + dp_cap(it, W, tv)
    if vc <= mc and vc < INF:
        return off + dp_val(it, tv, tw, W)
    if mc < INF:
        return off + mitm(it, W)
    return off + frontier(it, W)


def solve_case(items, W):
    # Filter with a comprehension (faster than the append loop), then
    # total the usable weights/values in one plain pass.
    us = [(w, v) for w, v in items if w <= W and v > 0]
    if not us:
        return 0
    tw = 0
    tv = 0
    for w, v in us:
        tw += w
        tv += v
    return solve2(us, W, tw, tv)


def main():
    try:
        names = sorted(os.listdir('/input'))
    except OSError:
        names = []
    if names:
        fn = names[0]
        stem = fn[:-3] if fn.endswith('.in') else fn
        with open('/input/' + fn, 'rb') as f:
            data = f.read()
    else:
        data = sys.stdin.buffer.read()
        stem = 'out'
    nums = list(map(int, data.split()))
    if not nums:
        return
    t = nums[0]
    p = 1
    out = []
    for _ in range(t):
        n = nums[p]
        W = nums[p + 1]
        p += 2
        if n == 0:
            out.append('0')
            continue
        if n <= 64:
            items = [(nums[p + 2 * i], nums[p + 2 * i + 1]) for i in range(n)]
            p += 2 * n
            out.append(str(solve_case(items, W)))
            continue
        ws = nums[p:p + 2 * n:2]
        vs = nums[p + 1:p + 2 * n:2]
        p += 2 * n
        if n > 3 * W and W <= 100000:
            it, tw, tv = group_by_weight(zip(ws, vs), W)
            if not it:
                out.append('0')
                continue
            out.append(str(tv if tw <= W else solve2(it, W, tw, tv, True)))
            continue
        # All-fit check without the max() pass: weights are >= 1
        # (RULES.txt), so tw <= W already implies every weight fits.
        # sum(vs) is only computed on the all-fit path now.
        tw = sum(ws)
        if tw <= W:
            out.append(str(sum(vs)))
            continue
        it = []
        tw = 0
        tv = 0
        for w, v in zip(ws, vs):
            if w <= W and v > 0:
                it.append((w, v))
                tw += w
                tv += v
        if not it:
            out.append('0')
            continue
        out.append(str(tv if tw <= W else solve2(it, W, tw, tv)))
    try:
        os.makedirs('/output', exist_ok=True)
        with open('/output/' + stem + '.out', 'w') as f:
            f.write('\n'.join(out) + '\n')
    except OSError:
        sys.stdout.write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
