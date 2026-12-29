"""Saddlepoint approximation (SPA) for retrospective score statistics.

A score S = sum_i a_i x_i with fixed coefficients a (a weighted null
residual) and independently drawn genotypes x_i has cumulant generating
function

    K(t) = sum_i log sum_k p_ik exp(t a_i (v_k - E[x_i])).

Frequencies may be pooled empirical frequencies or sample-specific
probabilities conditional on covariates (as in SPAmix). Each tail is the Barndorff-Nielsen
form p = Phi(-r*), r* = w + log(v / w) / w, with w = sign(t) sqrt(2 (t x -
K(t))) and v = t sqrt(K''(t)) at the saddlepoint K'(t) = x, found by
Newton's method from the normal approximation's root x / K''(0), kept inside
a bracket (K' is increasing) and using K' and K'' only until the root is
found. This is the same order
as Lugannani-Rice, cannot go negative, and yields log p directly. It
corrects the skew of low-frequency variants and of heavy-tailed residuals
(rare outcomes, variable weights), where a few samples carry the score.

At the edge of the support (within rounding) the tail is exact: the
probability that every sample takes its extreme value. A score beyond the
support, an invalid variance ratio or an unresolved root leaves the tail
unavailable: its p-value is NaN, and its reason is counted
(:data:`SPA_UNAVAILABLE`).
"""

from __future__ import annotations

import math
import os
import sys
import warnings

import numpy as np
from scipy.special import log_ndtr

from mixmogam._fast import HAS_NUMBA

if HAS_NUMBA:
    from numba import njit, prange
else:
    prange = range

# Why a requested tail is unavailable: status codes 1, 2 and 3 (0 is a result).
SPA_UNAVAILABLE = ("invalid_rescaling", "unresolved_root", "beyond_support")
_CENTER_SD = 0.05


def _cgf(t, a, v, p):
    """K, K' and K'' at t for coefficients a, support v and frequencies p."""
    k0 = 0.0
    k1 = 0.0
    k2 = 0.0
    for i in range(a.size):
        pi = p[i] if p.ndim == 2 else p
        center = 0.0
        if p.ndim == 2:
            for k in range(v.size):
                center += pi[k] * v[k]
        top = -math.inf
        for k in range(v.size):
            if pi[k] > 0 and t * a[i] * (v[k] - center) > top:
                top = t * a[i] * (v[k] - center)
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        for k in range(v.size):
            if pi[k] > 0:
                vk = v[k] - center
                e = pi[k] * math.exp(t * a[i] * vk - top)
                s0 += e
                s1 += e * vk
                s2 += e * vk * vk
        mean = s1 / s0
        k0 += top + math.log(s0)
        k1 += a[i] * mean
        k2 += a[i] * a[i] * (s2 / s0 - mean * mean)
    return k0, k1, k2


def _cgf12(t, a, v, p):
    """K' and K'' of :func:`_cgf` (no logarithm: K itself is needed only at
    the root)."""
    k1 = 0.0
    k2 = 0.0
    for i in range(a.size):
        pi = p[i] if p.ndim == 2 else p
        center = 0.0
        if p.ndim == 2:
            for k in range(v.size):
                center += pi[k] * v[k]
        top = -math.inf
        for k in range(v.size):
            if pi[k] > 0 and t * a[i] * (v[k] - center) > top:
                top = t * a[i] * (v[k] - center)
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        for k in range(v.size):
            if pi[k] > 0:
                vk = v[k] - center
                e = pi[k] * math.exp(t * a[i] * vk - top)
                s0 += e
                s1 += e * vk
                s2 += e * vk * vk
        mean = s1 / s0
        k1 += a[i] * mean
        k2 += a[i] * a[i] * (s2 / s0 - mean * mean)
    return k1, k2


def _cgf_empirical4_eval(t, a, v, p, need_k0):
    """Shared four-slot empirical CGF kernel for pooled (1-D) frequencies ``p``
    and already-centered support ``v``. Hoists the active-support extrema out
    of the sample loop and avoids exp(0) at the maximizing term while keeping
    the exact summation order of :func:`_cgf`."""
    k0 = 0.0
    k1 = 0.0
    k2 = 0.0
    vmin = math.inf
    vmax = -math.inf
    for k in range(4):
        if p[k] > 0:
            vmin = min(vmin, v[k])
            vmax = max(vmax, v[k])
    for i in range(a.size):
        x = t * a[i]
        top = x * (vmax if x >= 0.0 else vmin)
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        for k in range(4):
            if p[k] > 0:
                vk = v[k]
                term = x * vk
                e = p[k] if term == top and math.isfinite(top) else p[k] * math.exp(term - top)
                s0 += e
                s1 += e * vk
                s2 += e * vk * vk
        mean = s1 / s0
        if need_k0:
            k0 += top + math.log(s0)
        k1 += a[i] * mean
        k2 += a[i] * a[i] * (s2 / s0 - mean * mean)
    return k0, k1, k2


def _cgf_empirical4(t, a, v, p):
    """K, K' and K'' for a shared four-point empirical genotype support."""
    return _cgf_empirical4_eval(t, a, v, p, True)


def _cgf12_empirical4(t, a, v, p):
    """K' and K'' of :func:`_cgf_empirical4` (no logarithm)."""
    _, k1, k2 = _cgf_empirical4_eval(t, a, v, p, False)
    return k1, k2


def _support(a, v, p):
    """Infimum and supremum of S (the limits of K' at -inf and +inf)."""
    if p.ndim == 2:
        lo, hi = 0.0, 0.0
        for i in range(a.size):
            center, vmin, vmax = 0.0, math.inf, -math.inf
            for k in range(v.size):
                center += p[i, k] * v[k]
                if p[i, k] > 0:
                    vmin, vmax = min(vmin, v[k]), max(vmax, v[k])
            x, y = a[i] * (vmin - center), a[i] * (vmax - center)
            lo, hi = lo + min(x, y), hi + max(x, y)
        return lo, hi
    vmin = math.inf
    vmax = -math.inf
    for k in range(v.size):
        if p[k] > 0:
            vmin = min(vmin, v[k])
            vmax = max(vmax, v[k])
    lo = 0.0
    hi = 0.0
    for i in range(a.size):
        if a[i] > 0:
            hi += a[i] * vmax
            lo += a[i] * vmin
        else:
            hi += a[i] * vmin
            lo += a[i] * vmax
    return lo, hi


def _endpoint(a, v, p, upper):
    """log P(S = sup S) (``upper``) or log P(S = inf S): the product over
    samples of the probability of the value that maximizes (minimizes)
    a_i v, tied support values summed; a_i = 0 contributes one. Also the
    distance from that edge to the nearest other value of S (inf if none)."""
    total, gap = 0.0, math.inf
    for i in range(a.size):
        if a[i] == 0.0:
            continue
        pi = p[i] if p.ndim == 2 else p
        high = (a[i] > 0.0) == upper
        best = -math.inf if high else math.inf
        for k in range(v.size):
            if pi[k] > 0:
                best = max(best, v[k]) if high else min(best, v[k])
        mass = 0.0
        for k in range(v.size):
            if pi[k] > 0:
                if v[k] == best:
                    mass += pi[k]
                else:
                    gap = min(gap, abs(a[i] * (v[k] - best)))
        total += math.log(mass)
    return total, gap


def _rstar(cgf, a, v, p, x):
    """r* of the tail at x, inside the support of S: P(S >= x) = Phi(-r*)
    for x > 0 and P(S <= x) = Phi(r*) for x < 0; nan when the root cannot
    be bracketed. ``cgf`` is :func:`_cgf` or a counterpart."""
    # Bracket the root of K'(t) = x, then Newton steps kept inside it.
    lo, hi = 0.0, 0.0
    if x > 0:
        hi = 1.0
        while cgf(hi, a, v, p)[1] < x:
            lo = hi
            hi *= 2.0
            if hi > 1e8:
                return math.nan
    else:
        lo = -1.0
        while cgf(lo, a, v, p)[1] > x:
            hi = lo
            lo *= 2.0
            if lo < -1e8:
                return math.nan
    t = 0.5 * (lo + hi)
    for _ in range(200):
        k0, k1, k2 = cgf(t, a, v, p)
        f = k1 - x
        if f > 0:
            hi = t
        else:
            lo = t
        step = f / k2 if k2 > 0 else 0.0
        new = t - step
        if not (lo < new < hi) or k2 <= 0:
            new = 0.5 * (lo + hi)
        if abs(new - t) <= 1e-14 * max(1.0, abs(t)):
            t = new
            break
        t = new
    else:
        return math.nan
    k0, k1, k2 = cgf(t, a, v, p)
    inner = t * x - k0
    if inner <= 0 or k2 <= 0:
        return math.nan
    w = math.copysign(math.sqrt(2.0 * inner), t)
    return w + math.log(t * math.sqrt(k2) / w) / w


def _rstar_newton(cgf, cgf12, a, v, p, x, t0):
    """:func:`_rstar` with the root of K'(t) = x found by Newton's method
    from ``t0`` (the normal approximation's root x / K''(0)), evaluating K'
    and K'' only (``cgf12``) until the root and the full ``cgf`` once there:
    about three evaluations per tail instead of seven. A step that leaves
    the bracket bisects it, or doubles t while the bracket is open. The root
    is the same to rounding; the tail formula is :func:`_rstar`'s."""
    lo, hi = (0.0, math.inf) if x > 0 else (-math.inf, 0.0)
    t = t0
    for _ in range(200):
        k1, k2 = cgf12(t, a, v, p)
        f = k1 - x
        if f == 0.0:
            break
        if f > 0:
            hi = t
        else:
            lo = t
        newton = False
        new = t
        if k2 > 0:
            new = t - f / k2
            if new == t:  # the step is below one unit in the last place
                break
            newton = lo < new < hi
        if not newton:
            new = 2.0 * t if (math.isinf(lo) or math.isinf(hi)) else 0.5 * (lo + hi)
        # After a Newton step this small the error is of the order of its
        # square; a bisection or doubling step needs the bracket closed.
        done = abs(new - t) <= (1e-9 if newton else 1e-15) * abs(new)
        t = new
        if done:
            break
    else:
        return math.nan
    k0, k1, k2 = cgf(t, a, v, p)
    inner = t * x - k0
    if inner <= 0 or k2 <= 0:
        return math.nan
    w = math.copysign(math.sqrt(2.0 * inner), t)
    return w + math.log(t * math.sqrt(k2) / w) / w


def _tail(cgf, cgf12, support, endpoint, a, v, p, x, k2_0, newton):
    """One tail at x as (r*, nan) inside the support of S: r* from
    :func:`_rstar_newton` from x / K''(0) (``k2_0``), or :func:`_rstar`'s
    bracket search if Newton fails or is disabled. At or beyond the edge
    on x's side it is (nan, the exact log tail): ``endpoint``'s log P(S =
    edge) when x equals the edge to rounding of the support's width, -inf
    beyond it. Inside the edge x is the edge only while no other value of
    S lies nearer. ``support`` and ``endpoint`` are :func:`_support` and
    :func:`_endpoint` or their binomial counterparts."""
    if math.isnan(x):
        return math.nan, math.nan
    if x == 0.0:
        return 0.0, math.nan  # Both two-sided tests give p = 1 at the null center.
    lo_sup, hi_sup = support(a, v, p)
    # A bound on the rounding of the n-term sums behind x and the edge.
    tol = 4.0 * (a.size + 1) * 2.220446049250313e-16 * (hi_sup - lo_sup)
    past = x - hi_sup if x > 0 else lo_sup - x  # how far x lies past its edge
    if past > tol:
        return math.nan, -math.inf
    if past >= -tol:
        log_edge, gap = endpoint(a, v, p, x > 0)
        # A tiny a_i puts atoms within the tolerance; the edge mass alone
        # would leave them out of the tail.
        if past >= -0.5 * gap:
            return math.nan, log_edge
    # Near the centre the O(t^2) deviance loses significant digits and
    # r* divides its error by w twice. Use the local normal approximation
    # inside the central binomial fallback, after the exact support checks.
    if 0.0 < k2_0 < math.inf and abs(x) <= _CENTER_SD * math.sqrt(k2_0):
        return x / math.sqrt(k2_0), math.nan
    if not newton:
        return _rstar(cgf, a, v, p, x), math.nan
    t0 = x / k2_0 if k2_0 > 0 and math.isfinite(k2_0) else math.copysign(1.0, x)
    if math.isfinite(t0):
        rstar = _rstar_newton(cgf, cgf12, a, v, p, x, t0)
        if not math.isnan(rstar):
            return rstar, math.nan
    return _rstar(cgf, a, v, p, x), math.nan


def _binomial_cgf(t, a, af, called):
    """Centred CGF for independent Binomial(2, af), conditional on calls."""
    k0 = k1 = k2 = 0.0
    for i in range(a.size):
        if not called[i]:
            continue  # a fixed imputed call has no centred contribution
        p = af[i]
        x = t * a[i]
        if x > 30.0:
            e = math.exp(-x)
            denom = p + (1.0 - p) * e
            logpart = x + math.log(denom)
            prob = p / denom
            diff = prob - p
            curvature = p * (1.0 - p) * e / (denom * denom)
        elif x < -30.0:
            e = math.exp(x)
            denom = (1.0 - p) + p * e
            logpart = math.log(denom)
            prob = p * e / denom
            diff = prob - p
            curvature = p * (1.0 - p) * e / (denom * denom)
        else:
            e = math.expm1(x)
            denom = 1.0 + p * e
            logpart = math.log1p(p * e)
            prob = p * (1.0 + e) / denom
            diff = p * (1.0 - p) * e / denom
            curvature = prob * (1.0 - prob)
        if abs(x) < 1e-4:
            pq = p * (1.0 - p)
            k0 += pq * x * x * (1.0 + (1.0 - 2.0 * p) * x / 3.0
                                 + (1.0 - 6.0 * pq) * x * x / 12.0)
        else:
            k0 += 2.0 * (logpart - p * x)
        k1 += 2.0 * a[i] * diff
        k2 += 2.0 * a[i] * a[i] * curvature
    return k0, k1, k2


def _binomial_cgf12(t, a, af, called):
    """K' and K'' of :func:`_binomial_cgf` (the same terms, no logarithm)."""
    k1 = k2 = 0.0
    for i in range(a.size):
        if not called[i]:
            continue
        p = af[i]
        x = t * a[i]
        if x > 30.0:
            e = math.exp(-x)
            denom = p + (1.0 - p) * e
            diff = p / denom - p
            curvature = p * (1.0 - p) * e / (denom * denom)
        elif x < -30.0:
            e = math.exp(x)
            denom = (1.0 - p) + p * e
            diff = p * e / denom - p
            curvature = p * (1.0 - p) * e / (denom * denom)
        else:
            e = math.expm1(x)
            denom = 1.0 + p * e
            prob = p * (1.0 + e) / denom
            diff = p * (1.0 - p) * e / denom
            curvature = prob * (1.0 - prob)
        k1 += 2.0 * a[i] * diff
        k2 += 2.0 * a[i] * a[i] * curvature
    return k1, k2


def _binomial_support(a, af, called):
    lo = hi = 0.0
    for i in range(a.size):
        if called[i]:
            x = -2.0 * a[i] * af[i]
            y = 2.0 * a[i] * (1.0 - af[i])
            lo += min(x, y)
            hi += max(x, y)
    return lo, hi


def _binomial_endpoint(a, af, called, upper):
    """:func:`_endpoint` of :func:`_binomial_support`: a called genotype is
    2 with probability af^2 and 0 with (1 - af)^2, one allele from the next
    genotype; an uncalled one is fixed."""
    total, gap = 0.0, math.inf
    for i in range(a.size):
        if called[i] and a[i] != 0.0:
            total += 2.0 * (math.log(af[i]) if (a[i] > 0.0) == upper else math.log1p(-af[i]))
            gap = min(gap, abs(a[i]))
    return total, gap


def _binomial_boundary(a, af, called, x, both):
    """Flag scores too near a support boundary for stable comparison."""
    out = np.empty(af.shape[0], dtype=np.bool_)
    magnitude = 0.0
    for ai in a:
        magnitude += abs(ai)
    margin = max(1e-7, 128.0 * 2.220446049250313e-16 * (a.size + 1)) * max(1.0, magnitude)
    for r in range(af.shape[0]):
        lo, hi = _binomial_support(a, af[r], called[r])
        point = abs(x[r]) if both else x[r]
        out[r] = abs(point - lo) <= margin or abs(point - hi) <= margin
        if both:
            out[r] = out[r] or abs(-point - lo) <= margin or abs(-point - hi) <= margin
    return out


def _row(cgf, cgf12, support, endpoint, a, v, p, x, k2_0, both, newton):
    """:func:`_tail` of one score as (r*, exact log tail) at |x| and at -|x|
    (``both``), or at x and nan."""
    up, exact_up = _tail(cgf, cgf12, support, endpoint, a, v, p, abs(x) if both else x, k2_0, newton)
    lo, exact_lo = math.nan, math.nan
    if both:
        lo, exact_lo = _tail(cgf, cgf12, support, endpoint, a, v, p, -abs(x), k2_0, newton)
    return up, lo, exact_up, exact_lo


# One kernel per law, for one and for several workers. Each names its cumulant
# functions instead of taking them as arguments: a compiled function in a cached
# signature is recognized in no other process, so every run would compile the
# kernel again and grow the cache until Numba can no longer write it.
def _rows_general(a, values, freqs, x, k2_0, up, lo, exact_up, exact_lo, both, newton):
    for r in range(values.shape[0]):
        up[r], lo[r], exact_up[r], exact_lo[r] = _row(
            _cgf, _cgf12, _support, _endpoint, a, values[r], freqs[r], x[r], k2_0[r], both, newton)


def _rows_empirical4(a, values, freqs, x, k2_0, up, lo, exact_up, exact_lo, both, newton):
    for r in range(values.shape[0]):
        up[r], lo[r], exact_up[r], exact_lo[r] = _row(
            _cgf_empirical4, _cgf12_empirical4, _support, _endpoint, a, values[r], freqs[r], x[r], k2_0[r],
            both, newton)


def _rows_binomial(a, af, called, x, k2_0, up, lo, exact_up, exact_lo, both, newton):
    for r in range(af.shape[0]):
        up[r], lo[r], exact_up[r], exact_lo[r] = _row(
            _binomial_cgf, _binomial_cgf12, _binomial_support, _binomial_endpoint, a, af[r], called[r], x[r],
            k2_0[r], both, newton)


def _rows_general_parallel(a, values, freqs, x, k2_0, up, lo, exact_up, exact_lo, both, newton):
    for r in prange(values.shape[0]):
        up[r], lo[r], exact_up[r], exact_lo[r] = _row(
            _cgf, _cgf12, _support, _endpoint, a, values[r], freqs[r], x[r], k2_0[r], both, newton)


def _rows_empirical4_parallel(a, values, freqs, x, k2_0, up, lo, exact_up, exact_lo, both, newton):
    for r in prange(values.shape[0]):
        up[r], lo[r], exact_up[r], exact_lo[r] = _row(
            _cgf_empirical4, _cgf12_empirical4, _support, _endpoint, a, values[r], freqs[r], x[r], k2_0[r],
            both, newton)


def _rows_binomial_parallel(a, af, called, x, k2_0, up, lo, exact_up, exact_lo, both, newton):
    for r in prange(af.shape[0]):
        up[r], lo[r], exact_up[r], exact_lo[r] = _row(
            _binomial_cgf, _binomial_cgf12, _binomial_support, _binomial_endpoint, a, af[r], called[r], x[r],
            k2_0[r], both, newton)


if HAS_NUMBA:
    _cgf = njit(cache=True)(_cgf)
    _cgf12 = njit(cache=True)(_cgf12)
    _cgf_empirical4_eval = njit(inline="always", cache=True)(_cgf_empirical4_eval)
    _cgf_empirical4 = njit(cache=True)(_cgf_empirical4)
    _cgf12_empirical4 = njit(cache=True)(_cgf12_empirical4)
    _support = njit(cache=True)(_support)
    _endpoint = njit(cache=True)(_endpoint)
    _binomial_cgf = njit(cache=True)(_binomial_cgf)
    _binomial_cgf12 = njit(cache=True)(_binomial_cgf12)
    _binomial_support = njit(cache=True)(_binomial_support)
    _binomial_endpoint = njit(cache=True)(_binomial_endpoint)
    _binomial_boundary = njit(cache=True)(_binomial_boundary)
    # These take functions, so only the kernels that call them are cached.
    _rstar = njit(_rstar)
    _rstar_newton = njit(_rstar_newton)
    _tail = njit(_tail)
    _row = njit(_row)
    _rows_general = njit(cache=True)(_rows_general)
    _rows_empirical4 = njit(cache=True)(_rows_empirical4)
    _rows_binomial = njit(cache=True)(_rows_binomial)
    _rows_general_parallel = njit(parallel=True, cache=True)(_rows_general_parallel)
    _rows_empirical4_parallel = njit(parallel=True, cache=True)(_rows_empirical4_parallel)
    _rows_binomial_parallel = njit(parallel=True, cache=True)(_rows_binomial_parallel)


def _run_rows(serial, parallel, n_threads, k, *args):
    """A row kernel on up to ``n_threads`` Numba workers for ``k`` scores."""
    if n_threads > 1 and HAS_NUMBA:
        from mixmogam._vb import _numba_thread_limit
        with _numba_thread_limit(min(n_threads, max(k, 1))):
            parallel(*args)
    else:
        serial(*args)


def _log_pvalues(up, lo, exact_up, exact_lo, both, scores, status):
    """log p of each score from its tails' r* or exact log tails. A tail
    beyond the support on the score's own side, or an unresolved one, makes
    log p NaN and records its reason in ``status`` (int8, the code of each
    :data:`SPA_UNAVAILABLE` reason plus one), which keeps earlier codes."""
    with np.errstate(invalid="ignore"):
        if both:
            log_p = np.logaddexp(np.where(np.isnan(exact_up), log_ndtr(-up), exact_up),
                                 np.where(np.isnan(exact_lo), log_ndtr(lo), exact_lo))
            own = np.where(scores < 0, exact_lo, exact_up)
        else:  # r* carries the sign of the score
            own = exact_up
            log_p = np.minimum(np.log(2.0) + np.where(np.isnan(own), log_ndtr(-np.abs(up)), own), 0.0)
    status[(status == 0) & (own == -np.inf)] = 3
    invalid = ~np.isfinite(log_p) | (log_p > 0)
    status[(status == 0) & invalid & np.isfinite(scores)] = 2
    log_p[status != 0] = np.nan
    return log_p


_UNAVAILABLE_WARNING = "saddlepoint approximation failed for "


def _caller_level() -> int:
    """``stacklevel`` of the innermost frame outside mixmogam, for a warning
    issued by the function that calls this (``skip_file_prefixes`` before
    Python 3.12): the user's call, however deep the package code below it."""
    package = os.path.dirname(os.path.abspath(__file__)) + os.sep
    frame, level = sys._getframe(1), 1
    while frame is not None and os.path.abspath(frame.f_code.co_filename).startswith(package):
        frame, level = frame.f_back, level + 1
    return level


def _warn_unavailable(counts):
    """One RuntimeWarning, at the user's call, naming the unavailable tails
    counted in ``counts`` (reason: count); none when every count is zero."""
    if any(counts.values()):
        detail = ", ".join(f"{reason}={count}" for reason, count in counts.items() if count)
        warnings.warn(f"{_UNAVAILABLE_WARNING}{sum(counts.values())} score(s) "
                      f"({detail}); their p-values are NaN", RuntimeWarning, stacklevel=_caller_level())


def _unavailable(status):
    """Counts of unavailable tails by :data:`SPA_UNAVAILABLE` reason, and one
    RuntimeWarning naming them."""
    counts = dict(zip(SPA_UNAVAILABLE, np.bincount(status, minlength=4)[1:].tolist()))
    _warn_unavailable(counts)
    return counts


def _binomial_spa(u, a, af, called, missing_mean, *, var_ratio=1.0,
                  two_sided="distance", n_threads=1, variance=None, status=None):
    """SPA for conditional binomial calls and fixed mean-imputed missing calls.
    Unavailable tails are NaN as in :func:`spa_pvalue`; ``status`` is its
    ``_status``."""
    if two_sided not in ("distance", "doubled"):
        raise ValueError("two_sided must be 'distance' or 'doubled'")
    a = np.ascontiguousarray(a, dtype=np.float64)
    af = np.ascontiguousarray(af, dtype=np.float64)
    called = np.ascontiguousarray(called, dtype=np.bool_)
    if (af.ndim != 2 or called.shape != af.shape or a.ndim != 1 or af.shape[1] != a.size
            or not np.isfinite(af).all() or not np.isfinite(a).all()
            or np.any(af <= 0) or np.any(af >= 1)):
        raise ValueError("conditional allele frequencies must lie between zero and one")
    k = af.shape[0]
    missing_mean = np.broadcast_to(np.asarray(missing_mean, dtype=np.float64), (k,))
    scores = np.broadcast_to(np.asarray(u, dtype=np.float64), (k,))
    ratio = np.broadcast_to(np.asarray(var_ratio, dtype=np.float64), (k,))
    expected = (2.0 * af * called) @ a + missing_mean * ((~called) @ a)
    with np.errstate(invalid="ignore"):  # spa_pvalue reports an invalid ratio
        x = np.ascontiguousarray((scores - expected) * np.sqrt(ratio))
    both = two_sided == "distance"
    if variance is None:
        variance = (2.0 * af * (1.0 - af) * called) @ (a * a)
    # Retain the generic calculation near zero, at support boundaries, for
    # degenerate rows and for nonfinite inputs. In those regions even tiny
    # changes in rounding can materially change the saddlepoint result.
    near = ((np.abs(x) <= _CENTER_SD * np.sqrt(variance)) | ~np.isfinite(x) | (variance <= 0)
            | _binomial_boundary(a, af, called, x, both))
    p, log_p = np.empty(k), np.empty(k)
    codes = np.empty(k, dtype=np.int8) if status is None else status
    good = ~near
    if np.any(good):
        all_good = bool(np.all(good))
        probs = af if all_good else af[good]
        masks = called if all_good else called[good]
        scores_good = x if all_good else x[good]
        k2_0 = np.ascontiguousarray(variance if all_good else variance[good], dtype=np.float64)
        up, lo = np.empty(scores_good.size), np.empty(scores_good.size)
        exact_up, exact_lo = np.empty(scores_good.size), np.empty(scores_good.size)
        _run_rows(_rows_binomial, _rows_binomial_parallel, n_threads, scores_good.size, a, probs, masks,
                  scores_good, k2_0, up, lo, exact_up, exact_lo, both, True)
        good_codes = np.zeros(scores_good.size, dtype=np.int8)
        log_good = _log_pvalues(up, lo, exact_up, exact_lo, both, scores_good, good_codes)
        p[good], log_p[good], codes[good] = np.exp(log_good), log_good, good_codes
    if np.any(near):
        prob = af[near]
        mask = called[near]
        freqs = np.stack([(1 - prob)**2 * mask, 2 * prob * (1 - prob) * mask,
                          prob**2 * mask, ~mask], axis=-1)
        count = int(np.count_nonzero(near))
        values = np.column_stack([np.zeros(count), np.ones(count), np.full(count, 2.),
                                  missing_mean[near]])
        near_codes = np.empty(count, dtype=np.int8)
        # Conditional frequencies tell spa_pvalue to center the raw score.
        p[near], log_p[near] = spa_pvalue(scores[near], a, values, freqs, var_ratio=ratio[near],
                                         two_sided=two_sided, n_threads=n_threads,
                                         _newton=False, _status=near_codes)
        codes[near] = near_codes
    if status is None:
        _unavailable(codes)
    return p, log_p


def spa_pvalue(u, a, values, freqs, *, var_ratio=1.0, two_sided: str = "distance",
               n_threads: int = 1, _newton: bool = True,
               _status: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Two-sided saddlepoint p-values (and their logs) of scores ``u``.

    ``a`` (n,) holds the coefficients shared by the scores and ``u`` (k,)
    the observed scores sum_i a_i x_i. Row r of ``values`` and ``freqs``
    (k, s) is the support and frequency of variant r's genotype values
    (zero frequencies pad unused points); each support is centred at its
    mean. Alternatively, ``freqs`` has shape (k, n, s): each sample has
    its own distribution, and its expectation is subtracted from the
    observed score and CGF. This conditions the entire tail on covariates,
    rather than correcting only the variance. The centred scores are
    multiplied by sqrt(``var_ratio``) (scalar or
    (k,)) before the tails are evaluated: a variance correction (lambda, or
    the CGF variance over the test's) applied to the statistic, as SAIGE
    applies its variance ratio. ``two_sided="distance"`` adds the tails
    beyond +-|u|, as SPAtest, SAIGE and REGENIE do; ``"doubled"`` doubles
    the tail beyond u (at most one), LDAK's default. This targets half
    the level per tail. ``n_threads`` > 1 evaluates the
    variants on up to that many Numba workers, with unchanged values.
    ``_newton=False`` keeps the earlier bracket search for the saddlepoint;
    :func:`_binomial_spa` uses it for scores near zero and support
    boundaries, where the tail formula amplifies rounding. A zero centered
    score gives p = 1. A score at the edge of its support (to rounding)
    gets the exact tail, the probability that every sample takes its
    extreme value. A tail that cannot be computed is unavailable, never
    replaced by another approximation: the score lies beyond the support
    on its own side, ``var_ratio`` is not finite and positive, or the
    saddlepoint root is unresolved. Its p-value is NaN, and one
    RuntimeWarning counts the reasons (:data:`SPA_UNAVAILABLE`). A given
    ``_status`` (int8, (k,)) instead receives each score's code (0 for a
    result, else the reason's index plus one) and nothing is warned.
    """
    if two_sided not in ("distance", "doubled"):
        raise ValueError("two_sided must be 'distance' or 'doubled'")
    a = np.ascontiguousarray(a, dtype=np.float64)
    values = np.atleast_2d(np.asarray(values, dtype=np.float64))
    freqs = np.ascontiguousarray(np.atleast_2d(freqs), dtype=np.float64)
    conditional = freqs.ndim == 3
    expected = (values.shape[0], a.size, values.shape[-1]) if conditional else values.shape
    if a.ndim != 1 or values.ndim != 2 or freqs.shape != expected:
        raise ValueError("values must be (k, s), freqs (k, s) or (k, n, s), and a (n,)")
    k = values.shape[0]
    total = freqs.sum(axis=-1, keepdims=True)
    if (not np.isfinite(freqs).all() or not np.isfinite(values).all()
            or not np.isfinite(a).all() or np.any(freqs < 0) or np.any(total <= 0)):
        raise ValueError("genotype frequencies must be nonnegative with a positive total")
    freqs = freqs / total
    scores = np.broadcast_to(np.asarray(u, dtype=np.float64), (k,))
    a2 = a * a
    if conditional:
        scores = scores - np.einsum("ris,rs,i->r", freqs, values, a)
        # K''(0), the score's variance: only the root search's start.
        mean = np.einsum("ris,rs->ri", freqs, values)
        k2_0 = (np.einsum("ris,rs->ri", freqs, values * values) - mean * mean) @ a2
    else:
        values = values - np.sum(values * freqs, axis=1, keepdims=True)
        k2_0 = np.sum(freqs * values * values, axis=1) * float(np.sum(a2))
    values = np.ascontiguousarray(values)
    k2_0 = np.ascontiguousarray(k2_0, dtype=np.float64)
    ratio = np.broadcast_to(np.asarray(var_ratio, dtype=np.float64), (k,))
    status = np.empty(k, dtype=np.int8) if _status is None else _status
    status[...] = ~(np.isfinite(ratio) & (ratio > 0)) & ~np.isnan(scores)  # code 1
    with np.errstate(invalid="ignore"):
        x = np.ascontiguousarray(np.where(status == 1, np.nan, scores * np.sqrt(ratio)))
    up, lo = np.empty(k), np.empty(k)
    exact_up, exact_lo = np.empty(k), np.empty(k)
    both = two_sided == "distance"
    kernels = ((_rows_empirical4, _rows_empirical4_parallel) if not conditional and values.shape[1] == 4
               else (_rows_general, _rows_general_parallel))
    _run_rows(*kernels, n_threads, k, a, values, freqs, x, k2_0, up, lo, exact_up, exact_lo, both, bool(_newton))
    log_p = _log_pvalues(up, lo, exact_up, exact_lo, both, x, status)
    if _status is None:
        _unavailable(status)
    return np.exp(log_p), log_p
