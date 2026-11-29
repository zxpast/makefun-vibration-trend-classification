"""Vibration trend classification and onset estimation (v3).

Reads one JSON line {"timestamps": [...], "values": [...]} from each .in file
in MAKEFUN_INPUT_DIR (default /input) and writes one JSON line
{"label": ..., "onset_time": ...} to the same-stem .out file in
MAKEFUN_OUTPUT_DIR (default /output). Python 3.13 stdlib only, deterministic.

Method (all in log space, where the baseline is multiplicative):
  1. Split low "floor" readings (inactive periods) from active readings by
     a dominant log-gap in the value distribution, validated by time
     interleaving / level resumption / a small-short upper cluster at a
     time extreme. v3: a small upper cluster (<15 readings) must also pass
     a glitch guard (>=6 readings, or a >=10x level ratio, or a close
     pair in time+value), so a handful of x5 glitches can no longer be
     mistaken for the active level with the whole series as "floor".
  2. Rules A/B on the active set (count glitches during active periods,
     drop lone glitches during inactive periods).
  3. Robust change-point scan (CUSUM on de-glitched log values) under the
     confirmation counts/spans of the brief.
  4. Shape tests on a 5-reading running-median series (daily cycle,
     glitches and lognormal noise suppressed): a two-model kink fit
     (flat+flat vs flat+log-linear) over a window from the series start
     to tau_star + w, so a gradual rise's onset stays inside the window
     even though the raw CUSUM split lands late on monotone trends.
     Rise iff flat+line clearly beats two flats, or the smoothed level
     is still climbing at the end (measured from the flat+flat kink,
     never from the flat+line kink: the line kink lands ~10 days before
     a step, which would fake "climbing" on every step).
  5. Rule C: a clear upward departure confined to the last 2-5 active
     readings, less than 7 days old, is insufficient_data.
  6. Onset: rises, and steps with a small shift, use the first persistent
     departure of a +-4.5-day running median from the pre-change level
     (nearly unbiased for steps; +2..3 days for gradual rises, inside
     the +-4-day checker tolerance). Steps with a large shift keep the
     v2 bracket midpoint between the last pre-consistent and first
     post-consistent reading. Spikes keep the v2 bracket onset.

v3 changes vs v2 (measured on the 96-case synthetic suite, fixed generator):
  - floor-split glitch guard (d): fixes no_change misread as
    insufficient_data when x5 glitches fake an active level.
  - smoothed-series kink fit + B-vs-A / still-climbing rise decision:
    fixes rise_slow / rise_lin misread as step_stable.
  - departure onset on the wide running median: fixes onset misses on
    rise_exp / rise_lin / rise_slow / step_small (raw CUSUM + bracket
    were 5-12 days late; the flat+line kink tau is 5-9 days early on
    concave rises).
  - synthetic rule-A generator fixed separately (it produced ~20 active
    readings, so its cases were not rule-A cases at all); solver was
    already correct there.
  - candidate (a) median-window CUSUM NOT adopted: the raw CUSUM already
    confirms correctly (no false confirms on the suite); a median CUSUM
    adds weekly-cycle aliasing risk to the confirmation gate. The
    median-smoothing benefit is realised in the kink / onset stages.
"""

import bisect
import json
import math
import os

LABELS = ("sustained_rise", "step_stable", "spike_recovery", "no_change",
          "insufficient_data")

GAP_MIN = math.log(1.45)


def med(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def _mad_sigma(vals):
    """Robust sigma from first differences (trend-robust)."""
    if len(vals) < 4:
        return 0.05
    d = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
    m = med(d)
    dev = sorted(abs(x - m) for x in d)
    mad = dev[len(dev) // 2] if len(dev) % 2 else 0.5 * (dev[len(dev) // 2 - 1] + dev[len(dev) // 2])
    s = 1.4826 * mad / math.sqrt(2.0)
    return s if s > 0.02 else 0.02


# ---------------------------------------------------------------- floor split

def floor_split(t, v):
    """Return list is_floor per reading."""
    n = len(v)
    if n < 4:
        return [False] * n
    order = sorted(range(n), key=lambda i: v[i])
    sv = [v[i] for i in order]
    span = t[-1] - t[0]
    if span <= 0:
        return [False] * n
    gaps = []
    for k in range(n - 1):
        if sv[k] <= 0 or sv[k + 1] <= 0:
            continue
        g = math.log(sv[k + 1] / sv[k])
        if g >= GAP_MIN:
            gaps.append((g, k))
    gaps.sort(reverse=True)
    if not gaps:
        return [False] * n
    w = max(3.0, span / 25.0)
    for _g, k in gaps:
        thr = sv[k]
        lo_t = [t[i] for i in range(n) if v[i] <= thr]
        hi_t = [t[i] for i in range(n) if v[i] > thr]
        if len(hi_t) < 1 or len(lo_t) < 1:
            continue
        # (d) glitch guard for a small upper cluster: a handful of isolated
        # x5 glitches sits far above the series level and would otherwise
        # pass test (a) below, labelling the whole series as "floor".
        # A genuine small active set has >=6 readings, or a >=10x level
        # ratio, or at least one close pair in time+value.
        if len(hi_t) < 15:
            hi_v = [v[i] for i in range(n) if v[i] > thr]
            lo_v = [v[i] for i in range(n) if v[i] <= thr]
            hi_med = med([math.log(max(x, 1e-12)) for x in hi_v])
            lo_med = med([math.log(max(x, 1e-12)) for x in lo_v])
            ratio_ok = hi_med - lo_med >= math.log(10.0)
            close_pair = False
            hi_pairs = sorted(zip(hi_t, hi_v))
            for a in range(len(hi_pairs) - 1):
                t1, v1 = hi_pairs[a]
                t2, v2 = hi_pairs[a + 1]
                if v1 > 0 and v2 > 0 and t2 - t1 <= 3.0 and \
                        abs(math.log(v2 / v1)) <= 0.30:
                    close_pair = True
                    break
            if not (len(hi_t) >= 6 or ratio_ok or close_pair):
                continue
        # (a) interleaving: lower readings with an upper reading nearby
        hi_sorted = sorted(hi_t)
        inter = 0
        for tt in lo_t:
            j = bisect.bisect_left(hi_sorted, tt)
            if (j < len(hi_sorted) and hi_sorted[j] - tt <= w) or \
               (j > 0 and tt - hi_sorted[j - 1] <= w):
                inter += 1
        if lo_t and inter / len(lo_t) >= 0.30:
            return [vv <= thr for vv in v]
        # (b) upper cluster small/short and sitting at a time extreme
        if len(hi_t) >= 2 and (len(hi_t) < 15 or (max(hi_t) - min(hi_t)) < 14.0):
            lo_sorted = sorted(lo_t)
            p90 = lo_sorted[int(0.9 * (len(lo_sorted) - 1))]
            p10 = lo_sorted[int(0.1 * (len(lo_sorted) - 1))]
            after = sum(1 for tt in hi_t if tt > p90)
            before = sum(1 for tt in hi_t if tt < p10)
            if after >= 0.8 * len(hi_t) or before >= 0.8 * len(hi_t):
                return [vv <= thr for vv in v]
        # (c) lower block strictly inside the active range, level resumes
        lo_min, lo_max = min(lo_t), max(lo_t)
        hi_before = [math.log(v[i]) for i in range(n)
                     if v[i] > thr and t[i] < lo_min]
        hi_after = [math.log(v[i]) for i in range(n)
                    if v[i] > thr and t[i] > lo_max]
        if hi_before and hi_after:
            if abs(med(hi_before) - med(hi_after)) <= 0.20:
                return [vv <= thr for vv in v]
    return [False] * n


# ---------------------------------------------------------------- glitches

def glitch_mask(st, sy, sigma):
    """True where a reading is an isolated value-glitch.

    Neighbours on both sides must agree with each other while the reading
    itself deviates far from them, so genuine steps / spike plateaus are
    never flagged.
    """
    n = len(sy)
    out = [False] * n
    thr = max(0.45, 5.0 * sigma)
    for i in range(n):
        pre = sy[max(0, i - 3):i]
        post = sy[i + 1:i + 4]
        if len(pre) < 2 or len(post) < 2:
            continue
        mpre, mpost = med(pre), med(post)
        if abs(mpre - mpost) > 0.25:
            continue
        if abs(sy[i] - 0.5 * (mpre + mpost)) > thr:
            out[i] = True
    return out


# ---------------------------------------------------------------- windows

def window_medians(st, sy, width):
    """Time-window medians; returns (centres, medians, counts)."""
    if not st:
        return [], [], []
    t0, t1 = st[0], st[-1]
    if t1 - t0 <= 0:
        return [t0], [med(sy)], [len(sy)]
    centres, mvals, cnts = [], [], []
    a = t0
    while a < t1:
        b = a + width
        seg = [y for tt, y in zip(st, sy) if a <= tt < b or (b >= t1 and tt == t1)]
        if len(seg) >= 2:
            centres.append(0.5 * (a + min(b, t1)))
            mvals.append(med(seg))
            cnts.append(len(seg))
        a = b
    return centres, mvals, cnts


def running_median(st, sy, k=5):
    """Centred running median (k readings); returns (st, smoothed)."""
    n = len(sy)
    h = k // 2
    out = []
    for i in range(n):
        lo = max(0, i - h)
        hi = min(n, i + h + 1)
        out.append(med(sy[lo:hi]))
    return st, out


def running_median_time(st, sy, half_width=4.5):
    """Time-window running median (+-half_width days); returns (st, smoothed).

    A +-4.5-day window spans more than one weekly cycle, so the weekly
    cycle that dominates the per-reading variation is averaged out while
    a step edge stays sharp (the median flips when half the window is
    past the edge) and a rise is tracked with ~no lag.
    """
    n = len(st)
    out = []
    for i in range(n):
        lo = bisect.bisect_left(st, st[i] - half_width)
        hi = bisect.bisect_right(st, st[i] + half_width)
        out.append(med(sy[lo:hi]))
    return st, out


# ---------------------------------------------------------------- rule C

def rule_c_triggers(st, sy, sigma):
    """Tail-only upward departure of 2-5 readings, <7 days old."""
    n = len(st)
    if n < 8:
        return False
    width = max(3.0, (st[-1] - st[0]) / 20.0)
    for k in (2, 3, 4, 5):
        if n - k < 5:
            continue
        tail_t = st[n - k:]
        tail_y = sy[n - k:]
        pre_y = sy[:n - k]
        base = med(pre_y)
        tail_med = med(tail_y)
        if tail_med - base <= max(0.12, 3.5 * sigma / math.sqrt(k)):
            continue
        # every tail reading clearly above baseline (no decayed transient)
        if min(tail_y) <= base + 0.05:
            continue
        # not a decay: last reading still at least as high as the first
        if tail_y[-1] < tail_y[0] - max(0.10, 2.0 * sigma):
            continue
        # not a return to an earlier high regime
        _wc, wv, _wn = window_medians(st[:n - k], pre_y, width)
        if any(abs(w - tail_med) <= 0.12 for w in wv):
            continue
        mid = 0.5 * (st[n - k - 1] + st[n - k])
        if st[-1] - mid < 7.0:
            return True
    return False


# ---------------------------------------------------------------- spike

def spike_check(st, sy, sigma):
    """Return (is_spike, run_start, run_end, base, peak).

    A genuine spike is a sustained multi-day elevation far above the
    baseline that then recovers, with enough readings before onset to
    confirm it (so a brief restart transient at the start of a series
    never counts).
    """
    n = len(sy)
    if n < 12:
        return (False, 0, 0, 0.0, 0.0)
    k = max(3, n // 5)
    base = min(med(sy[:k]), med(sy[-k:]))
    peak = None
    peak_i = 0
    for i in range(0, n - 4):
        m = med(sy[i:i + 5])
        if peak is None or m > peak:
            peak, peak_i = m, i
    if peak is None or peak - base < 0.40:
        return (False, 0, 0, base, peak or base)
    cut = base + 0.4 * (peak - base)
    a = peak_i
    while a > 0 and sy[a - 1] > cut:
        a -= 1
    b = peak_i + 4
    while b < n - 1 and sy[b + 1] > cut:
        b += 1
    if b - a + 1 < 7 or st[b] - st[a] < 2.5:
        return (False, 0, 0, base, peak)
    # confirmation before onset: >=6 readings spanning >=10 days
    if a < 6 or st[a - 1] - st[0] < 10.0:
        return (False, 0, 0, base, peak)
    after = sy[b + 1:]
    after_t = st[b + 1:]
    if len(after) < 5 or (after_t[-1] - after_t[0]) < 3.0:
        return (False, 0, 0, base, peak)
    rec = med(after)
    if rec - base > max(0.30, 0.40 * (peak - base)):
        return (False, 0, 0, base, peak)
    if peak - rec < 0.25:
        return (False, 0, 0, base, peak)
    return (True, a, b, base, peak)


# ---------------------------------------------------------------- onset fit

def _prefix(arr):
    p = [0.0]
    for x in arr:
        p.append(p[-1] + x)
    return p


def kink_fit_range(st, sy, lo_w, hi_w):
    """Two-model kink fit over a FIXED window [lo_w, hi_w].

    Model A: flat before tau, flat after tau.  Model B: flat before tau,
    log-linear after tau (continuous at tau, slope >= 0).  Stage 1 scores
    every candidate tau with L2/mean via prefix sums, separately per
    model; stage 2 refines each model's winner with medians/L1 over
    +-7 days.  Returns (resA, resB, lossA1, lossB1) with resA =
    (loss, tau, pre, post) and resB = (loss, tau, pre, post, slope)
    from stage 2 (L1), and lossA1/lossB1 the stage-1 L2 minima (the L2
    ratio separates gradual rises from steps better than L1, because L2
    penalises the curvature a two-flat fit leaves on a rise).
    """
    n = len(st)
    m_all = med(sy) if n else 0.0
    tau_fb = st[0] if n else 0.0

    def fallback():
        return ((0.0, tau_fb, m_all, m_all),
                (0.0, tau_fb, m_all, m_all, 0.0), 0.0, 0.0)

    if n < 12:
        return fallback()
    i0 = bisect.bisect_left(st, lo_w)
    i1 = bisect.bisect_left(st, hi_w)
    if i1 - i0 < 8:
        return fallback()
    wy = sy[i0:i1]
    wt = st[i0:i1]
    m = len(wy)
    py = _prefix(wy)
    py2 = _prefix([v * v for v in wy])
    pt = _prefix(wt)
    pt2 = _prefix([v * v for v in wt])
    pty = _prefix([a * b for a, b in zip(wt, wy)])

    bestA = None  # (loss, tau, pre, post)
    bestB = None  # (loss, tau, pre, post, slope)
    for ci in range(1, m):
        tau = wt[ci]
        npre, npost = ci, m - ci
        if npre < 3 or npost < 3:
            continue
        if wt[ci - 1] - wt[0] < 3.0 or wt[-1] - wt[ci] < 3.0:
            continue
        spre = py[ci] / npre
        spost = (py[m] - py[ci]) / npost
        la = (py2[ci] - npre * spre * spre
              + (py2[m] - py2[ci]) - npost * spost * spost)
        # model B: post line y = spre + s*(t - tau), s >= 0 (least squares)
        s1 = py[m] - py[ci]
        stt = pt[m] - pt[ci]
        stt2 = pt2[m] - pt2[ci]
        sty = pty[m] - pty[ci]
        syy = py2[m] - py2[ci]
        num = 0.0
        den = 0.0
        for j in range(ci, m):
            dt = wt[j] - tau
            num += dt * (wy[j] - spre)
            den += dt * dt
        slope = num / den if den > 1e-12 else 0.0
        if slope < 0:
            slope = 0.0
        lb = (syy - 2 * spre * s1 - 2 * slope * (sty - tau * s1)
              + npost * spre * spre + 2 * spre * slope * (stt - npost * tau)
              + slope * slope * (stt2 - 2 * tau * stt + npost * tau * tau))
        loss_b = (py2[ci] - npre * spre * spre) + max(lb, 0.0)
        if bestA is None or la < bestA[0]:
            bestA = (la, tau, spre, spost)
        if bestB is None or loss_b < bestB[0]:
            bestB = (loss_b, tau, spre, spost, slope)
    if bestA is None or bestB is None:
        return fallback()

    def refine(model, tau1, pre1, post1):
        cands = sorted(set([tt for tt in wt if abs(tt - tau1) <= 7.0] + [tau1]))
        best_r = None
        for tc in cands:
            pre_seg = [yy for tt, yy in zip(wt, wy) if tt < tc]
            post_seg = [yy for tt, yy in zip(wt, wy) if tt >= tc]
            if len(pre_seg) < 3 or len(post_seg) < 3:
                continue
            pm = med(pre_seg)
            if model == "A":
                qm = med(post_seg)
                loss = sum(abs(yy - pm) for yy in pre_seg) + sum(abs(yy - qm) for yy in post_seg)
                cand = (loss, tc, pm, qm)
            else:
                num = den = 0.0
                for tt, yy in zip(wt, wy):
                    if tt >= tc:
                        dt = tt - tc
                        num += dt * (yy - pm)
                        den += dt * dt
                slope = num / den if den > 1e-12 else 0.0
                if slope < 0:
                    slope = 0.0
                loss = sum(abs(yy - pm) for yy in pre_seg) + sum(
                    abs(yy - (pm + slope * (tt - tc))) for tt, yy in zip(wt, wy) if tt >= tc)
                cand = (loss, tc, pm, med(post_seg), slope)
            if best_r is None or cand[0] < best_r[0]:
                best_r = cand
        if best_r is not None:
            return best_r
        if model == "A":
            return (float("inf"), tau1, pre1, post1)
        return (float("inf"), tau1, pre1, post1, 0.0)

    resA = refine("A", bestA[1], bestA[2], bestA[3])
    resB = refine("B", bestB[1], bestB[2], bestB[3])
    return (resA, resB, bestA[0], bestB[0])


def bracket_onset(st, sy, tau, pre, post, sigma):
    """Midpoint between last pre-consistent and first post-consistent reading."""
    shift = post - pre
    if shift <= 0:
        return tau
    thr = max(1.5 * sigma, 0.2 * shift)
    lo = pre + thr
    hi = post - thr
    if hi <= lo:
        return tau
    lo_t = None
    hi_t = None
    for tt, yy in zip(st, sy):
        if tt < tau - 30.0 or tt > tau + 30.0:
            continue
        if yy < lo:
            lo_t = tt
        elif yy > hi and lo_t is not None and hi_t is None:
            hi_t = tt
            break
    if lo_t is None or hi_t is None:
        return tau
    return 0.5 * (lo_t + hi_t)


def end_level_test(st, sy, tau):
    """Late-minus-early smoothed level after tau; None if too little data.

    For a sustained rise the level keeps climbing to the end; for a step
    the post level is flat, so late - early is ~0.
    """
    if not st:
        return None
    early = [y for tt, y in zip(st, sy) if tau + 3.0 <= tt < tau + 10.0]
    late = [y for tt, y in zip(st, sy) if tt > st[-1] - 10.0]
    if len(early) < 3 or len(late) < 3:
        return None
    return med(late) - med(early)


def departure_onset(st, sy, tau_anchor, pre, delta, persist=5):
    """First time the series persistently leaves pre+delta.

    Scans forward from tau_anchor - 20 days; returns the time of the
    first reading above pre+delta whose next `persist` readings have a
    median above pre+delta as well. None if never found.
    """
    n = len(st)
    if n < persist + 1:
        return None
    start = bisect.bisect_left(st, tau_anchor - 20.0)
    for j in range(start, n - persist):
        if sy[j] > pre + delta:
            if med(sy[j:j + persist]) > pre + delta:
                return st[j]
    return None


def ramp_midpoint_onset(st, sy, tau_anchor, pre=None, delta=0.0, half=10.0,
                        frac=0.5, span_days=20.0):
    """Onset as the midpoint of the local-slope ramp around tau_anchor.

    Local slope = least-squares slope over [t-half, t+half]. Around a
    change the slope ramps from ~0 to its post-change plateau over
    +-half days; the ramp's midpoint (slope = frac * plateau) is the
    onset. The wide window averages out the weekly cycle. When `pre`
    is given, the level must also have left pre+delta at the crossing
    time: a cycle upswing in a sparse region can fake the slope alone,
    and a level bump can fake the departure alone, but the two together
    (plus the slope still above threshold 5 days later) only happen at
    a genuine change. None if never found.
    """
    n = len(st)
    if n < 10:
        return None

    def local_slope(j):
        lo = bisect.bisect_left(st, st[j] - half)
        hi = bisect.bisect_right(st, st[j] + half)
        if hi - lo < 5:
            return None
        xs = st[lo:hi]
        ys = sy[lo:hi]
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        den = sum((x - mx) ** 2 for x in xs)
        if den <= 1e-12:
            return None
        return num / den

    pts = []
    for j in range(n):
        if st[j] < tau_anchor - span_days or st[j] > tau_anchor + span_days:
            continue
        s = local_slope(j)
        if s is not None:
            pts.append((st[j], s, j))
    if len(pts) < 5:
        return None
    slopes = sorted(s for _, s, _ in pts)
    plateau = slopes[int(0.9 * (len(slopes) - 1))]
    if plateau <= 0.005:
        return None
    thr = frac * plateau
    for idx, (tt, s, j) in enumerate(pts):
        if s <= thr:
            continue
        if pre is not None and sy[j] <= pre + delta:
            continue
        # persistence: slope 5 days later still above threshold
        later = None
        for tt2, s2, _j2 in pts[idx + 1:]:
            if tt2 >= tt + 5.0:
                later = s2
                break
        if later is not None and later > thr:
            return tt
        if later is None:
            return tt
    return None


def slope_departure_onset(st, sy, tau_anchor, slope_thr=0.015, half=5.0,
                          persist=2):
    """First time the local slope persistently exceeds slope_thr.

    Local slope = least-squares slope over [t-half, t+half]. Scans
    forward from tau_anchor - 20 days; the slope must stay above the
    threshold at the next `persist` centres as well. Drift-immune: a
    slow pre-onset drift (~0.009/day) stays below the threshold while a
    genuine rise (0.02-0.05/day) and a step edge (shift/9 days) cross
    it. None if never found.
    """
    n = len(st)
    if n < 7:
        return None

    def local_slope(j):
        lo = bisect.bisect_left(st, st[j] - half)
        hi = bisect.bisect_right(st, st[j] + half)
        if hi - lo < 5:
            return None
        xs = st[lo:hi]
        ys = sy[lo:hi]
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        den = sum((x - mx) ** 2 for x in xs)
        if den <= 1e-12:
            return None
        return num / den

    start = bisect.bisect_left(st, tau_anchor - 20.0)
    for j in range(start, n):
        s = local_slope(j)
        if s is None or s <= slope_thr:
            continue
        ok = True
        for jj in range(j + 1, min(j + 1 + persist, n)):
            sj = local_slope(jj)
            if sj is None or sj <= slope_thr:
                ok = False
                break
        if ok:
            return st[j]
    return None


# ---------------------------------------------------------------- main solve

def solve_case(t, v):
    n = len(t)
    if n == 0:
        return ("insufficient_data", None)
    is_floor = floor_split(t, v)
    act_t = [t[i] for i in range(n) if not is_floor[i]]
    act_v = [v[i] for i in range(n) if not is_floor[i]]
    if not act_t:
        return ("insufficient_data", None)
    y_all = [math.log(max(vv, 1e-12)) for vv in act_v]
    sigma = _mad_sigma(y_all) if len(y_all) >= 4 else 0.05
    gm = glitch_mask(act_t, y_all, sigma)
    # --- counting set for rules A/B ---
    cnt_t = []
    for i in range(n):
        if not is_floor[i]:
            # position(s) of this reading in the active series
            is_gl = False
            for j, tt in enumerate(act_t):
                if tt == t[i] and gm[j]:
                    is_gl = True
            if is_gl:
                prev_floor = (i == 0) or is_floor[i - 1]
                next_floor = (i == n - 1) or is_floor[i + 1]
                if prev_floor and next_floor:
                    continue  # glitch during an inactive period
            cnt_t.append(t[i])
        else:
            prev_act = (i > 0) and (not is_floor[i - 1])
            next_act = (i < n - 1) and (not is_floor[i + 1])
            if prev_act and next_act:
                cnt_t.append(t[i])  # dip glitch during an active period
    cnt_t = sorted(set(cnt_t))
    nact = len(cnt_t)
    span_act = (cnt_t[-1] - cnt_t[0]) if nact else 0.0
    if nact < 15 or span_act < 14.0:
        return ("insufficient_data", None)
    # --- shape series: active, de-glitched ---
    st, sy = [], []
    for j, (tt, yy) in enumerate(zip(act_t, y_all)):
        if not gm[j]:
            st.append(tt)
            sy.append(yy)
    if len(st) < 15:
        return ("insufficient_data", None)
    span = st[-1] - st[0]
    # --- CUSUM split (reading level, means, prefix sums) ---
    py = _prefix(sy)
    best_z, best_k, best_shift = 0.0, None, 0.0
    for k in range(1, len(st)):
        npre, npost = k, len(st) - k
        if npre < 6 or npost < 7:
            continue
        if st[k - 1] - st[0] < 10.0 or st[-1] - st[k] < 14.0:
            continue
        mpre = py[k] / npre
        mpost = (py[-1] - py[k]) / npost
        shift = mpost - mpre
        se = sigma * math.sqrt(1.0 / npre + 1.0 / npost)
        z = abs(shift) / se if se > 0 else 0.0
        if z > best_z:
            best_z, best_k, best_shift = z, k, shift
    tau_star = 0.5 * (st[best_k - 1] + st[best_k]) if best_k is not None else None
    confirmed = (best_k is not None and abs(best_shift) > 0.10 and best_z > 5.0)
    # --- spike check (both branches) ---
    is_spike, ra, rb, sbase, speak = spike_check(st, sy, sigma)
    if is_spike:
        w = min(25.0, max(12.0, span / 4.0))
        resA, resB, _la1, _lb1 = kink_fit_range(st, sy, st[ra] - w, st[ra] + w)
        tau = resA[1] if resA[0] <= resB[0] else resB[1]
        post_lvl = med(sy[ra:rb + 1])
        onset = bracket_onset(st, sy, tau, sbase, post_lvl, sigma)
        return ("spike_recovery", _clamp_onset(onset, t))
    if confirmed:
        # v3: kink fit on the 5-reading running-median series (daily cycle,
        # glitches and lognormal noise suppressed) over a window from the
        # series start to tau_star + w, so a gradual rise's onset stays
        # inside the window even though the raw CUSUM split lands late
        # on monotone trends.
        w = min(25.0, max(12.0, span / 4.0))
        ss_t, ss_y = running_median(st, sy, 5)
        resA, resB, lossA1, lossB1 = kink_fit_range(ss_t, ss_y, st[0], tau_star + w)
        lossA, tauA, preA, postA = resA
        lossB, tauB, preB, postB, slopeB = resB
        sig_s = 0.6 * sigma
        # onset estimators on a +-4.5-day running median (weekly cycle
        # averaged out). Pre level from the first 20 days (median-robust:
        # the pre region is flat, and a slow pre-onset drift cannot pull
        # the median). The level threshold is 0.10: the wide median still
        # wiggles +-0.05-0.08 from cycle residue and sparse windows, so
        # 0.06 false-fires.
        wm_t, wm_y = running_median_time(st, sy, 4.5)
        pre_end = st[0] + min(20.0, 0.25 * span)
        preW_vals = [y for tt, y in zip(wm_t, wm_y) if tt < pre_end]
        if len(preW_vals) < 5:
            preW_vals = [y for tt, y in zip(wm_t, wm_y)
                         if tt < min(tauA, tauB) - 5.0]
        preW = med(preW_vals) if len(preW_vals) >= 3 else preB
        sig_w = _mad_sigma(wm_y)
        delta = max(0.10, 2.5 * sig_w)
        # ramp at frac 0.5 (measured best: 0.65 shifts slow rises late,
        # a level condition on the ramp delays slow-linear rises).
        onset_ramp = ramp_midpoint_onset(wm_t, wm_y, tauB)
        onset_dep = departure_onset(wm_t, wm_y, tauB, preW, delta)
        # rise iff flat+line clearly beats two flats, or the smoothed
        # level is still climbing at the end (anchored at the flat+flat
        # kink tauA: the flat+line kink tauB lands ~10 days before a step
        # and would fake "climbing" on every step). The climb must also
        # be a substantial fraction of the change itself, so a step
        # followed by a slow post-step drift is not called a rise.
        b_wins = (lossB < 0.92 * lossA) and (slopeB * max(st[-1] - tauB, 0.0) > 0.12)
        climb = end_level_test(ss_t, ss_y, tauA)
        still_climbing = (climb is not None
                          and climb > max(0.10, 2.0 * sig_s)
                          and climb > 0.20 * (postA - preA))
        is_rise = b_wins or still_climbing
        if is_rise:
            # ramp midpoint first (unbiased for rises, cycle-robust),
            # then the kink tau.
            onset = onset_ramp if onset_ramp is not None else tauB
            return ("sustained_rise", _clamp_onset(onset, t))
        # step: for a small shift the per-reading bracket is unreliable
        # (weekly-cycle amplitude rivals the shift), so use the level
        # departure (sharp at the edge), then the ramp midpoint;
        # for a large shift the bracket is precise.
        if postA - preA <= 0.30:
            onset = onset_dep
            if onset is None:
                onset = onset_ramp if onset_ramp is not None else tauA
        else:
            onset = bracket_onset(st, sy, tauA, preA, postA, sigma)
        return ("step_stable", _clamp_onset(onset, t))
    # --- no confirmed change: rule C, else no_change ---
    if rule_c_triggers(st, sy, sigma):
        return ("insufficient_data", None)
    return ("no_change", None)


def _clamp_onset(onset, t):
    if onset is None:
        return None
    lo, hi = t[0], t[-1]
    if onset < lo:
        onset = lo
    if onset > hi:
        onset = hi
    return round(float(onset), 4)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        label, onset = solve_case(t, v)
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
