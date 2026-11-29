"""Vibration trend classification and onset estimation (make.fun).

Approach: detect low inactive floor readings by the largest log-gap in the
lower values; apply rules A/B (active count / span); deglitch isolated
spikes; find an upward change with a CUSUM split on log-values (confirmed
by an abrupt jump or a sustained post slope) or a whole-series trend;
classify the post-onset shape as spike (recovers), sustained rise (still
climbing at the end) or step (flat plateau); a lone elevated tail of 2-6
readings is insufficient_data (rule C / ambiguous zone).
"""
import json
import math
import os
from statistics import median


def med(a):
    return median(a) if a else 0.0


def lin_slope(x, y):
    n = len(x)
    if n < 3:
        return 0.0
    mx = sum(x) / n
    my = sum(y) / n
    den = sum((xi - mx) ** 2 for xi in x)
    if not den:
        return 0.0
    return sum((xi - mx) * (yi - my) for xi, yi in zip(x, y)) / den


def first_above(sm, thr):
    for i, v in enumerate(sm):
        if v > thr:
            return i
    return len(sm) - 1


def first_persistent(sm, thr, run=3):
    """First index where sm exceeds thr for `run` consecutive readings."""
    for i in range(len(sm) - run + 1):
        if all(sm[i + r] > thr for r in range(run)):
            return i
    return first_above(sm, thr)


def refine_onset(ta, sm, j, base, delta, k):
    """Onset from the transition band around the split k: average of the
    low-band crossing midpoint and a line fit through the rising edge
    extrapolated back to the baseline."""
    lo = base + 0.15 * delta
    hi = base + 0.45 * delta
    L = k
    while L > 2 and not (sm[L] < lo and sm[L - 1] < lo and sm[L - 2] < lo):
        L -= 1
    H = k
    while H < len(sm) - 1 and sm[H] <= hi:
        H += 1
    a = L + 1
    if a >= len(sm):
        return ta[k]
    mid_lo = (ta[a - 1] + ta[a]) / 2.0 if a > 0 else ta[a]
    pts = [i for i in range(a, H + 1) if lo < sm[i] < hi]
    ests = [mid_lo]
    if len(pts) >= 3 and ta[H] - ta[L] >= 4:
        sl = lin_slope([ta[i] for i in pts], [sm[i] for i in pts])
        if sl > 0:
            mt = sum(ta[i] for i in pts) / len(pts)
            my = sum(sm[i] for i in pts) / len(pts)
            t_on = (base - (my - sl * mt)) / sl
            lo_t = ta[a] - (ta[H] - ta[a]) if H > a else ta[0]
            ests.append(min(max(t_on, lo_t), ta[H]))
    return sum(ests) / len(ests)


def classify(ta, y, sm, k, sig):
    """k: hint split index. Returns (label, onset_time)."""
    m = len(y)
    pre = med(y[:max(6, k // 2)])
    postm = med(y[k:])
    dl = postm - pre
    if dl <= 0.05:
        return "no_change", None
    j = first_persistent(sm, pre + max(0.5 * dl, 3.0 * sig))
    post = sm[j:]
    peak = max(post)
    delta = peak - pre
    endn = max(3, len(post) // 5)
    endlev = med(post[-endn:])
    on = refine_onset(ta, sm, j, pre, delta, k)
    if delta > 0.05:
        jump = med(y[k:min(m, k + 5)]) - med(y[max(0, k - 5):k])
        if jump > 0.4 * delta:
            # abrupt step: the split itself brackets the onset
            on = (ta[k - 1] + ta[k]) / 2.0 if k > 0 else ta[k]
    if delta > 0.12 and endlev - pre < 0.55 * delta:
        hi_idx = [i for i in range(j, m) if sm[i] > pre + 0.5 * delta]
        if len(hi_idx) >= 4 and ta[hi_idx[-1]] - ta[hi_idx[0]] >= 2:
            return "spike_recovery", on
    t0, t1 = ta[j], ta[-1]
    cut = t0 + (t1 - t0) * 2.0 / 3.0
    idx = [i for i in range(j, m) if ta[i] >= cut]
    sl = lin_slope([ta[i] for i in idx], [sm[i] for i in idx]) if len(idx) >= 3 else 0.0
    early = med(post[:3])
    if sl * (t1 - cut) > 0.15 or (peak - endlev < 0.10 * delta
                                  and endlev - early > 0.30):
        return "sustained_rise", on
    return "step_stable", on


def tail_departure(ta, y, sm, sig):
    """Elevated tail of only 2-6 readings: rule C / ambiguous -> True."""
    m = len(y)
    for cnt in (2, 3, 4, 5, 6):
        if m - cnt < 10:
            continue
        base = med(y[:m - cnt])
        tail = y[m - cnt:]
        if med(tail) - base < max(0.15, 3 * sig):
            continue
        if tail[-1] - tail[0] < -0.20:
            continue  # decaying restart transient, not a departure
        if max(sm[:m - cnt]) >= med(tail) - 0.15:
            continue  # return to an earlier high regime
        return True
    return False


def solve(t, v):
    n = len(t)
    s = sorted(v)
    mid = s[n // 2]
    thr = None
    best = 2.0
    for i in range(n - 1):
        if s[i] <= 0 or s[i + 1] >= mid:
            continue
        r = s[i + 1] / s[i]
        if r > best:
            best = r
            thr = math.sqrt(s[i] * s[i + 1])
    if thr is None:
        # secondary: a low cluster interleaved in time with normal readings
        # (bridging values hide the gap from adjacent sorted values)
        pcts = [s[int(q * (n - 1) / 20)] for q in range(21)]
        cand = None
        for q in range(20):
            lo_p, hi_p = pcts[q], pcts[q + 1]
            if lo_p <= 0 or hi_p >= mid:
                continue
            r = hi_p / lo_p
            if r > 1.5 and (cand is None or r > cand[0]):
                cand = (r, math.sqrt(lo_p * hi_p))
        if cand is not None:
            t2 = cand[1]
            low_n = sum(1 for x in v if x <= t2)
            if 4 <= low_n < 0.4 * n:
                trans = 0
                prev = v[0] <= t2
                for x in v[1:]:
                    cur = x <= t2
                    if cur != prev:
                        trans += 1
                        prev = cur
                if trans >= 6:
                    thr = t2
    act = [i for i in range(n) if thr is None or v[i] > thr]
    ta = [t[i] for i in act]
    y = [math.log(v[i]) for i in act]
    m = len(act)
    if m < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    # deglitch: point far from both agreeing neighbours is isolated
    for i in range(m):
        lo = y[max(0, i - 3):i]
        hi = y[i + 1:i + 4]
        if lo and hi:
            if abs(med(lo) - med(hi)) < 0.35:
                mm = med(lo + hi)
                if abs(y[i] - mm) > 0.7:
                    y[i] = mm
        elif lo or hi:
            mm = med(lo or hi)
            if abs(y[i] - mm) > 0.9:
                y[i] = mm
    # short-run deglitch: a run of <=3 points far from agreeing outer
    # baselines on both sides is a transient/glitch cluster, not a change
    cand = [None] * m
    for i in range(m):
        lo = y[max(0, i - 8):max(0, i - 2)]
        hi = y[i + 3:i + 9]
        if len(lo) >= 2 and len(hi) >= 2:
            L, R = med(lo), med(hi)
            if abs(L - R) < 0.35:
                mid = (L + R) / 2.0
                if abs(y[i] - mid) > 0.35:
                    cand[i] = mid
    i = 0
    while i < m:
        if cand[i] is None:
            i += 1
            continue
        j = i
        while (j + 1 < m and cand[j + 1] is not None
               and (y[j + 1] - cand[j + 1]) * (y[i] - cand[i]) > 0):
            j += 1
        if j - i + 1 <= 3:
            for k in range(i, j + 1):
                y[k] = cand[k]
        i = j + 1
    d = [y[i + 1] - y[i] for i in range(m - 1)]
    dm = med(d)
    sig = max(0.02, 1.4826 * med([abs(x - dm) for x in d]) / math.sqrt(2))
    sm = [med(y[max(0, i - 2):i + 3]) for i in range(m)]
    # CUSUM split on means of log values
    pref = [0.0]
    for val in y:
        pref.append(pref[-1] + val)
    bestk, bestz = -1, 0.0
    for k in range(6, m - 6):
        if ta[k - 1] - ta[0] < 10 or ta[-1] - ta[k] < 14:
            continue
        n1, n2 = k, m - k
        dl = (pref[m] - pref[k]) / n2 - pref[k] / n1
        if dl <= 0.12:
            continue
        z = dl / (sig * math.sqrt(1 / n1 + 1 / n2))
        if z > bestz:
            bestz, bestk = z, k
    if bestk > 0 and bestz > 7:
        dl = (pref[m] - pref[bestk]) / (m - bestk) - pref[bestk] / bestk
        jump = med(y[bestk:min(m, bestk + 5)]) - med(y[max(0, bestk - 5):bestk])
        slope = lin_slope(ta[bestk:], y[bestk:])
        if jump > 0.45 * dl or slope * (ta[-1] - ta[bestk]) > 0.30:
            return classify(ta, y, sm, bestk, sig)
    # whole-series rising trend (slow / two-stage rise)
    slope = lin_slope(ta, y)
    if slope * (ta[-1] - ta[0]) > 0.35:
        base = med(y[:max(6, m // 5)])
        tot = med(y[-max(3, m // 10):]) - base
        if tot > 0.12:
            return classify(ta, y, sm, first_above(sm, base + 0.25 * tot), sig)
    if tail_departure(ta, y, sm, sig):
        return "insufficient_data", None
    return "no_change", None


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    for f in sorted(os.listdir(inp)):
        if not f.endswith(".in"):
            continue
        stem = f[:-3]
        try:
            with open(os.path.join(inp, f), encoding="utf-8") as fh:
                d = json.load(fh)
            label, onset = solve(d["timestamps"], d["values"])
        except Exception:
            label, onset = "no_change", None
        os.makedirs(outp, exist_ok=True)
        with open(os.path.join(outp, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
