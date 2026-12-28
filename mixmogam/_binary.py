"""Logistic null models and score passes for case-control HRATT.

The null model of a binary phenotype, logit P(y = 1) = X gamma + offset, is
fitted by Newton's method on the (sampling-weighted) log-likelihood
sum_i w_i [y_i eta_i - log(1 + exp(eta_i))], with step halving. Step 1 of
binary HRATT takes its working weights mu (1 - mu) from the covariate-only
fit. Step 2 refits a logistic null per group. It estimates the coefficient
of each cross-fitted LOCO score in [0, 1], trying the score as a fixed
offset if the free fit diverges with a positive slope score at zero, and
dropping it otherwise or if that fails too. In-sample scores always enter
as fixed offsets (coefficient one).
"""

from __future__ import annotations

from functools import cached_property

import numpy as np
from scipy import linalg
from scipy.special import expit

from mixmogam._fast import HAS_NUMBA


def _loglik(y, eta, w):
    # sum w [y eta - log(1 + e^eta)], stable for large |eta|
    return float(np.sum(w * (y * eta - np.logaddexp(0.0, eta))))


def null_logistic(y, X, weights=None, offset=None, *, max_iter: int = 50,
                  tol: float = 1e-10) -> dict:
    """Maximum (pseudo-)likelihood fit of logit P(y = 1) = X gamma + offset.

    ``y`` holds 0/1 outcomes, ``X`` the full design (with intercept),
    ``weights`` optional sampling weights and ``offset`` an optional fixed
    linear predictor. Newton steps with step halving, at most ``max_iter``,
    stop once the largest change in the fitted logits is within ``tol``
    relative to their scale (a log-likelihood plateau alone does not declare
    convergence, because quasi-separated directions keep stepping toward
    infinity while log-likelihood changes shrink exponentially). Returns
    ``gamma``, ``eta``, ``mu``, ``loglik``, ``iterations`` and ``converged``.
    A fitted covariate contribution above 30 in magnitude raises ValueError
    as a numerical warning of possible (quasi-)separation. A finite but
    extreme fit can also reach this limit.
    """
    y = np.asarray(y, dtype=np.float64)
    X = np.asarray(X, dtype=np.float64)
    n, q = X.shape
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=np.float64)
    off = np.zeros(n) if offset is None else np.asarray(offset, dtype=np.float64)
    if y.shape != (n,) or w.shape != (n,) or off.shape != (n,):
        raise ValueError("y, weights and offset must have one entry per row of X")
    # Start at the weighted prevalence through the least-squares fit of a
    # constant logit; with an intercept this is exact for the intercept.
    prevalence = float(np.sum(w * y) / np.sum(w))
    if not 0.0 < prevalence < 1.0:
        raise ValueError("the binary outcome needs both cases and controls")
    target = np.log(prevalence / (1.0 - prevalence)) - off
    gamma = linalg.lstsq(X, target, lapack_driver="gelsy")[0]
    eta = off + X @ gamma
    ll = _loglik(y, eta, w)
    converged, iterations = False, 0
    for iterations in range(1, max_iter + 1):
        mu = expit(eta)
        W = w * mu * (1.0 - mu)
        score = X.T @ (w * (y - mu))
        H = (X * W[:, None]).T @ X
        # Equilibrate this small system so a change of covariate units
        # does not make an otherwise well-conditioned solve singular.
        scale = np.sqrt(np.diag(H))
        scale[scale == 0] = 1.0
        H /= scale[:, None]
        H /= scale
        score /= scale
        try:
            step = linalg.solve(H, score, assume_a="pos")
        except (linalg.LinAlgError, ValueError):
            step = linalg.lstsq(H, score)[0]
        step /= scale
        t = 1.0
        while True:
            new_gamma = gamma + t * step
            new_eta = off + X @ new_gamma
            new_ll = _loglik(y, new_eta, w)
            # A rare stratum can overshoot to a saturated probability
            # even on a likelihood-improving step. Halve those jumps too.
            change = float(np.max(np.abs(new_eta - eta)))
            if (change <= 10 and new_ll >= ll - 1e-12 * max(1.0, abs(ll))) or t < 1e-10:
                break
            t *= 0.5
        gamma, eta, ll = new_gamma, new_eta, new_ll
        if not np.isfinite(ll) or np.any(np.abs(eta - off) > 30):
            raise ValueError("the binary outcome may be (quasi-)separated by the covariates "
                             "or the logistic fit is numerically extreme")
        if change <= tol * (1.0 + float(np.max(np.abs(eta)))):
            converged = True
            break
    mu = expit(eta)
    return {"gamma": gamma, "eta": eta, "mu": mu, "loglik": ll,
            "iterations": iterations, "converged": converged}


def loco_offsets(prediction, s, sy) -> np.ndarray:
    """Logit-scale LOCO polygenic scores from the step-1 predictions.

    Step 1 fits the row-scaled, standardized working response
    s (y - mu0) / (mu0 (1 - mu0)) / sy, so its prediction of group g is
    s * Z_{-g} beta / sy; the offset is that predictor unscaled. Projected
    and unprojected predictors differ by a vector in span(X), which the
    per-group null refit absorbs.
    """
    pred = np.asarray(prediction, dtype=np.float64)
    return pred * sy if s is None else pred * (sy / np.asarray(s, dtype=np.float64))[:, None]


def group_null_fits(y, X, offsets, weights=None, free_offset: bool = False) -> list:
    """Null logistic fits (``mu``, ``converged``) with each LOCO group's
    offset, sampling-weighted when there are weights.

    With ``free_offset`` (cross-fitted scores) the score's coefficient
    (``slope``) is kept in [0, 1]: fitted, with the score as a covariate
    (``X`` of the fit is the design with that column), when the estimate is
    positive and at most one; a fixed offset when it is above one or the fit
    diverges with a positive slope score at zero (the score separates the
    outcome); and the group is fitted without the score (``dropped``) when
    the estimate is not positive (the score anti-predicts: noise), the fit
    diverges with a slope score at zero that is not positive (reverse
    separation; the concave profile likelihood peaks at zero), the score
    lies in the span of the covariates, or the fixed-offset fit diverges as
    well. In-sample offsets have a fixed coefficient of one.
    """
    return [_group_null(y, X, offsets[:, g], weights, free_offset)
            for g in range(offsets.shape[1])]


def _group_null(y, X, o, weights, free_offset):
    if not free_offset:
        fit = null_logistic(y, X, weights=weights, offset=o)
        return {"mu": fit["mu"], "converged": fit["converged"], "gamma": fit["gamma"]}
    resid = o - X @ linalg.lstsq(X, o, lapack_driver="gelsy")[0]
    fit, design, slope, fit0, retry = None, X, 0.0, None, True
    if float(resid @ resid) > 1e-20 * max(float(o @ o), np.finfo(float).tiny):
        Xo = np.column_stack([X, o])
        try:
            fit = null_logistic(y, Xo, weights=weights)
        except ValueError:
            # A divergent fit has no direction. The slope's profile
            # log-likelihood is concave, so a slope score at zero that is
            # not positive puts its maximum on [0, 1] at zero.
            try:
                fit0 = null_logistic(y, X, weights=weights)
                retry = float(o @ ((1.0 if weights is None else weights) * (y - fit0["mu"]))) > 0.0
            except ValueError:
                pass
        if fit is not None and 0.0 < fit["gamma"][-1] <= 1.0:
            design, slope = Xo, float(fit["gamma"][-1])
        elif retry and (fit is None or fit["gamma"][-1] > 1.0):  # at most the score itself
            try:
                fit, slope = null_logistic(y, X, weights=weights, offset=o), 1.0
            except ValueError:
                fit = None
        else:
            fit = None
    if fit is None:
        fit, slope = (null_logistic(y, X, weights=weights) if fit0 is None else fit0), 0.0
    return {"mu": fit["mu"], "gamma": fit["gamma"], "converged": fit["converged"],
            "slope": slope, "dropped": slope == 0.0, "X": design}


class LocoNulls:
    """Small fitted logistic models. Reconstruct one group's sample vectors on demand."""

    def __init__(self, y, X, prediction, s, sy, weights, crossfit):
        self.y, self.X, self.prediction = y, X, prediction
        self.factor = sy if s is None else sy / np.asarray(s, dtype=np.float64)
        self.w = 1.0 if weights is None else weights
        self.models = []
        self.norms = np.empty(prediction.shape[1])
        variance = 0.0
        for g in range(prediction.shape[1]):
            offset = loco_offsets(prediction[:, g:g + 1], s, sy)[:, 0]
            fit = _group_null(y, X, offset, weights, crossfit)
            mu = fit.pop("mu")
            fit["augmented"] = fit.pop("X", X) is not X
            resid = self.w * (y - mu)
            self.norms[g] = resid @ resid
            self.models.append(fit)
            variance += np.var(offset)
        self.offset_sd = float(np.sqrt(variance / len(self.models)))

    @cached_property
    def strata(self):
        """Stratum labels if the design fits one mean per distinct row."""
        n, q = self.X.shape
        if q == 1:
            return np.zeros(n, dtype=np.intp)
        if np.unique(self.X[:q + 1], axis=0).shape[0] > q:
            return None  # typically enough to rule out continuous covariates
        levels, labels = np.unique(self.X, axis=0, return_inverse=True)
        return labels.reshape(-1) if levels.shape[0] == q else None

    def __getitem__(self, g):
        model = self.models[g]
        design = self.X
        if model["augmented"]:
            design = np.column_stack([design, self.prediction[:, g] * self.factor])
            eta = design @ model["gamma"]
        else:
            eta = design @ model["gamma"]
            if model.get("slope", 1.0) != 0.0:
                eta += self.prediction[:, g] * self.factor  # fixed coefficient of one
        return {"mu": expit(eta), "eta": eta, "X": design}

    def residual(self, g):
        return self.w * (self.y - self[g]["mu"])



def score_pass(lg, y, X, fits, weights=None, s=None, Q=None, cache=None) -> dict:
    """Logistic score statistics of every variant against its LOCO group.

    With W = w mu (1 - mu) of the group's null fit, H_j = X' W z_j and
    M = (X' W X)^-1, the covariate-adjusted genotype is g~ = z - X M H_j.
    Returned per variant: the score U = g~' w (y - mu) (equal to z' w
    (y - mu), since the null fit's residual is orthogonal to X), the
    information J = g~' W g~, and ``zvar``, the unweighted genotype
    variance after covariates, (sum z^2 - |Q_X' z|^2) / (n - q), of the
    retrospective test with its covariate-specific factor ``rho``
    (:func:`mixmogam.twostep._ancestry_ratio`; ``Q``: an orthonormal basis
    of ``X``, computed if not given); ``A`` holds the residuals
    w (y - mu), one column per group. One pass over the genotype slices;
    rows are decoded
    row-scaled (z~ = s z), so sample-side vectors are divided by s and
    squared-tile weights by s^2. ``cache`` (a dict) keeps the per-group
    sample-side matrices of the most recent group for later calls on
    further variants of the same samples. With compact LOCO nulls the
    residual columns in A are accessed as A(group). Rows flagged by
    ``masked`` require a called-only fit before testing.
    """
    from mixmogam.twostep import _ancestry_moments, _ancestry_ratio

    cache = {} if cache is None else cache
    n, q = X.shape
    if "binary_design" not in cache:
        if Q is None:
            Q = linalg.qr(X, mode="economic")[0]
        inv_s = np.ones(n) if s is None else 1.0 / np.asarray(s, dtype=np.float64)
        basis = Q if s is None else Q * inv_s[:, None]
        cache["binary_design"] = (Q, inv_s, inv_s * inv_s, basis)
    Q, inv_s, inv_v, basis = cache["binary_design"]
    w = 1.0 if weights is None else weights
    A = (fits.residual if isinstance(fits, LocoNulls)
         else np.column_stack([w * (y - f["mu"]) for f in fits]))

    def prepare(g):
        fit = fits[g]
        mu, Xg = fit["mu"], fit.get("X", X)
        resid = w * (y - mu)
        W = w * mu * (1.0 - mu)
        XW = Xg * W[:, None]
        a2 = resid * resid
        return (np.column_stack([resid * inv_s, XW * inv_s[:, None]]),
                np.column_stack([W * inv_v, inv_v]), linalg.inv(XW.T @ Xg),
                Xg.T @ resid, a2, _ancestry_moments(Q, a2))

    m = lg.m
    U, J, zvar, rho = np.zeros(m), np.zeros(m), np.zeros(m), np.zeros(m)
    masked = np.zeros(m, dtype=bool)
    tile = max(1, (16 * 1024**2) // max(8 * n, 1))
    for idx, g, Z64 in lg.wide_slices(tile):
        if cache.get("binary_group") != g:
            cache.pop("binary_side", None)
            cache["binary_side"] = prepare(g)
            cache["binary_group"] = g
        side, sq, M, Xr, a2, ancestry = cache["binary_side"]
        P = Z64 @ side
        cu = Z64 @ basis
        # Z64 is wide_slices()'s scratch tile and is not used unsquared again.
        Z2 = np.square(Z64, out=Z64) if Z64.flags.writeable else Z64 * Z64
        # No-call lookup entries are exactly zero. A called heterozygote
        # can also be zero at mean one. Only those ties need raw calls.
        masked[idx] = (Z2.min(axis=1) == 0) & (lg.sd[idx] > 0)
        ties = idx[masked[idx] & (lg.mean[idx] == 1)]
        if ties.size:
            masked[ties] = (lg.gt.G[:, ties] == -1).any(axis=0)
        S = Z2 @ sq
        zr, H = P[:, 0], P[:, 1:]
        MH = H @ M
        U[idx] = zr - MH @ Xr
        J[idx] = S[:, 0] - np.einsum("ij,ij->i", MH, H)
        zvar[idx] = (S[:, 1] - np.einsum("ij,ij->i", cu, cu)) / (n - q)
        rho[idx] = _ancestry_ratio(cu, S[:, 1], Q, lg.mean[idx], lg.sd[idx], a2,
                                   moments=ancestry)
        del side, sq, M, Xr, a2, ancestry
    return {"U": U, "J": J, "zvar": zvar, "rho": rho, "A": A, "masked": masked}


def _mask_blocks(lg, masked):
    """Yield one LOCO group and call mask at a time, retaining only a tile."""
    tile = min(512, max(1, (4 * 1024**2) // (8 * lg.n)))
    for idx, g in lg.slices(tile):
        js = idx[masked[idx]]
        if not js.size:
            continue
        calls = np.asarray(lg.gt.G[:, js]).T
        groups = {}
        for j, bits in enumerate(np.packbits(calls >= 0, axis=1)):
            groups.setdefault(bits.tobytes(), []).append(j)
        for rows in groups.values():
            obs = calls[rows[0]] >= 0
            yield js[rows], g, obs, calls[rows][:, obs]


def _gram(A, v):
    return (A * v[:, None]).T @ A


def _whitener(A):
    """T with (AT)'AT = I from the small A'A, faster than an SVD or QR of a
    tall A. None if the columns of A are too close to dependent for that."""
    d, V = linalg.eigh(A.T @ A)
    return V / np.sqrt(d) if d[0] > 1e-4 * d[-1] else None


class _Refits:
    """Refits one group's null on called samples from its full-sample fit."""

    def __init__(self, st, fits, g):
        self.y, self.w = st.y_raw, 1.0 if st.w is None else st.w
        self.model, self.eta = fits.models[g], fits[g]["eta"]
        self.o = fits.prediction[:, g] * fits.factor
        self.e = self.o - st.Q_raw @ (st.Q_raw.T @ self.o)
        D, self.fixed = st.Q_raw, 0.0
        if self.model["augmented"]:
            D = np.column_stack([D, self.e / np.sqrt(self.e @ self.e)])
        elif self.model.get("slope", 1.0):
            self.fixed = self.o
        mu = expit(self.eta)
        self.W = self.w * mu * (1.0 - mu)
        T = _whitener(D * np.sqrt(self.W)[:, None])
        self.D = None if T is None else D @ T  # D'WD = I

    def fit(self, gone, one_step=False):
        """Refit without the uncalled samples, for each row of the mask ``gone``.

        Returns the probabilities, the score residuals (zero where uncalled)
        and whether each is the fit :func:`_group_null` defines. Newton steps
        keep one Hessian, the full-sample one less the uncalled rows; the score
        alone decides where they end. The slope's profile log-likelihood is
        concave, so its score tells whether [0, 1] still has its maximum at
        the full-sample form (slope fitted, fixed or dropped). Refused: masks
        that remove half the information on a design direction, first steps
        above half a logit and null_logistic's limit on fitted logits."""
        if self.D is None:
            return None, None, np.zeros(len(gone), dtype=bool)
        lost = np.array([_gram(self.D[m], self.W[m]) for m in gone])
        ok = np.linalg.norm(lost, axis=(1, 2)) <= 0.5
        lost[~ok] = 0.0
        inverse = np.linalg.inv(np.eye(self.D.shape[1]) - lost)
        eta = np.repeat(self.eta[None], len(gone), axis=0)
        for k in range(1 if one_step else 50):
            r = np.where(gone, 0.0, self.w * (self.y - expit(eta)))
            step = ((r @ self.D)[:, None] @ inverse)[:, 0] @ self.D.T
            eta += step
            change = np.abs(np.where(gone, 0.0, step)).max(axis=1)
            if k == 0:
                ok &= change <= 0.5
            done = one_step | (change <= 1e-12 * (1.0 + np.abs(eta).max(axis=1)))
            if done[ok].all():
                break
        ok &= done & (np.abs(np.where(gone, 0.0, eta - self.fixed)).max(axis=1) <= 30.0)
        mu = expit(eta)
        r = np.where(gone, 0.0, self.w * (self.y - mu))
        if self.model["augmented"]:
            slope = eta @ self.e / (self.e @ self.e)
            ok &= (slope > 0.0) & (slope <= 1.0)
        elif "slope" in self.model:
            score = r @ self.o
            ok &= score > 0.0 if self.model["slope"] else score <= 0.0
        return mu, r, ok


def _central_tests(st, fits, masked, lam, rel, kappa_floor, threshold, one_step, sparse,
                   beta_z, se_z, p, chi2):
    """Fill in the masked rows with |z| <= ``threshold``, refitting the nulls
    of a tile of call masks together. Returns the rows still to be tested.

    Those are the tails, sparse markers with exact tests, markers uncalled
    in over 10% of all samples, cases or controls (so both classes remain
    below) and masks :class:`_Refits` refuses. After ``one_step`` only, all
    sparse markers and |z| > 1.75 (or 0.25 below ``threshold``) as well."""
    from scipy.stats import chi2 as chi2_dist

    y, Q = st.y_raw, st.Q_raw
    n, q = Q.shape
    arms = np.column_stack([np.ones(n), y, 1.0 - y])
    total = arms.sum(axis=0)
    if rel is not None:
        pairs = rel.upper.tocoo()
        Qi, Qj = Q[pairs.row], Q[pairs.col]
    if one_step:
        threshold = max(0.0, min(1.75, threshold - 0.25))
    left, last = masked.copy(), None
    for idx, g in st.lg.slices(min(512, max(1, (4 * 1024**2) // (8 * n)))):
        js = idx[masked[idx]]
        if not js.size:
            continue
        calls = np.asarray(st.lg.gt.G[:, js]).T
        lost = (calls < 0) @ arms
        size = n - lost[:, 0]
        few = _is_sparse(st.lg.mean[js], size, total[1] - lost[:, 1])
        keep = (10 * lost <= total).all(axis=1) & ~(few & (one_step or sparse.exact))
        if not keep.any():
            continue
        js, calls, size, few = js[keep], calls[keep], size[keep], few[keep]
        if g != last:
            refits, last = _Refits(st, fits, g), g
        # One fit per distinct mask.
        gone = calls < 0
        _, first, mask = np.unique(np.packbits(gone, axis=1), axis=0, return_index=True, return_inverse=True)
        gone, mask = gone[first], mask.reshape(-1)
        mu, r, ok = refits.fit(gone, one_step)
        if not ok.any():
            continue
        lost = np.array([Q[m].T @ Q[m] for m in gone])
        lost[~ok] = 0.0
        G = np.linalg.inv(np.eye(q) - lost)  # of Q'Q over the called samples
        W = np.where(gone, 0.0, refits.w * mu * (1.0 - mu))
        W[~ok] = refits.W
        H = np.linalg.inv(np.array([_gram(refits.D, v) for v in W]))
        factor = np.ones(len(gone))
        if rel is not None:
            for k in np.flatnonzero(ok):  # as in _called_null
                both = 2.0 * pairs.data * ~(gone[k, pairs.row] | gone[k, pairs.col])
                kappa = 1.0 + both @ (r[k, pairs.row] * r[k, pairs.col]) / (r[k] @ r[k])
                df = size[first[k]] - q
                den = df - both @ np.einsum("ij,ij->i", Qi @ G[k], Qj)
                factor[k] = kappa * (df / den if den > 0 else 1.0)
                ok[k] = kappa >= kappa_floor
        gone, r, W, G, H, factor, ok = (v[mask] for v in (gone, r, W, G, H, factor, ok))
        mean, sd = st.lg.mean[js], st.lg.sd[js]
        z = np.where(gone, 0.0, calls - mean[:, None])
        zz = np.einsum("ij,ij->i", z, z)
        cu = z @ Q
        coef = (cu[:, None] @ G)[:, 0]
        fit2 = np.einsum("ij,ij->i", cu, coef)
        rss = zz - fit2
        with np.errstate(divide="ignore", invalid="ignore"):
            # Allele frequencies as in _allele_probabilities.
            shrink = np.where(fit2 > 0, np.clip(1.0 - (q - 1) * rss / ((size - q) * fit2), 0.0, 1.0), 0.0)
            af = 0.5 * mean[:, None] + (0.5 * shrink[:, None] * coef) @ Q.T
            af = np.clip(af, 0.5 / size[:, None], 1.0 - 0.5 / size[:, None])
            pi = np.where(gone, 0.0, af * (1.0 - af))
            V = factor * rss / (size - q) * np.einsum("ij,ij,ij->i", pi, r, r) / (pi.sum(axis=1) / size)
            U = np.einsum("ij,ij->i", calls - 2.0 * af, r)
            W *= z
            info, h = np.einsum("ij,ij->i", W, z), W @ refits.D
            J = info - np.einsum("ij,ij->i", (h[:, None] @ H)[:, 0], h)
            stat = lam * U * U / V
            # Small differences of large sums are left to the refit.
            ok &= (rss > 1e-4 * zz) & (J > 1e-4 * info) & (V > 0) & (stat <= threshold * threshold)
        js, sd, U, V, J, stat = (v[ok] for v in (js, sd, U, V, J, stat))
        beta_z[js], se_z[js] = sd * U / J, sd * np.sqrt(V / lam) / J
        chi2[js], p[js] = stat, chi2_dist.sf(stat, 1)
        left[js] = False
        sparse.n_approx += int(few[ok].sum())
    return left


def _called_null(st, fits, refits, g, obs, crossfit, rel, kappa_floor):
    """Fit the same LOCO predictor on the called samples. A stratum can
    disappear altogether, so restrict the design to its remaining span."""
    from mixmogam.twostep import _kappa_guard, _subset_basis

    y = st.y_raw[obs]
    if not y.size or y.min() == y.max():
        return None
    if fits.strata is not None:
        size, cases = np.bincount(fits.strata[obs]), np.bincount(fits.strata[obs], weights=y)
        if np.any((size > 0) & ((cases == 0) | (cases == size))):
            return None  # one class in a stratum: no finite fit
    Q = st.Q_raw[obs]
    T = _whitener(Q)
    Q = _subset_basis(Q) if T is None else Q @ T
    df = y.size - Q.shape[1]
    if df <= 0:
        return None
    w = None if st.w is None else st.w[obs]
    offset = (fits.prediction[:, g] * fits.factor)[obs]
    if not offset.any() and fits.strata is not None:
        # Saturated strata: each binomial MLE is the weighted proportion
        # on that stratum's called samples. Empty strata have no entries.
        labels = fits.strata[obs]
        mass = np.bincount(labels, weights=w)
        count = np.bincount(labels, weights=y if w is None else y * w)
        mu = count[labels] / mass[labels]
        if mu.min() < expit(-30.) or mu.max() > expit(30.):
            return None
        design = Q
    else:
        mu, _, ok = refits.fit(~obs[None])
        if ok[0]:
            mu, design = mu[0, obs], refits.D[obs]
        else:
            try:
                fit = _group_null(y, Q, offset, w, crossfit)
            except ValueError:  # (quasi-)separation on this subset
                return None
            if not fit["converged"]:
                return None
            mu, design = fit["mu"], fit.get("X", Q)
    w = 1.0 if w is None else w
    a = w * (y - mu)
    root = np.sqrt(w * mu * (1.0 - mu))
    weighted = design * root[:, None]
    T = _whitener(weighted)
    weighted = linalg.qr(weighted, mode="economic")[0] if T is None else weighted @ T
    factor = 1.0
    if rel is not None:
        # Zero extension restricts Phi to called pairs in both quadratics.
        padded = np.zeros((obs.size, Q.shape[1] + 1))
        padded[obs, 0], padded[obs, 1:] = a, Q
        kappa = _kappa_guard(rel.kappa(padded[:, :1]), kappa_floor)[0]
        den = df - rel.quad(padded[:, 1:]).sum()
        factor = kappa * (df / den if den > 0 else 1.0)
    return Q, a, root, weighted, factor


def called_tests(st, fits, masked, crossfit, lam, rel, kappa_floor, threshold, two_sided,
                 n_threads, status, beta_z, se_z, p, chi2, sparse, *, screen_missing=False):
    """Replace masked rows in place. The screen, slope and tail must all
    use the same centred score on the same samples. ``screen_missing``
    accepts clearly central tests after one Newton step of the refit."""
    from mixmogam._spa import _binomial_spa, spa_pvalue
    from mixmogam.twostep import _allele_probabilities, _saddlepoint_tails

    n_spa, failed, last = 0, False, None
    left = _central_tests(st, fits, masked, lam, rel, kappa_floor, threshold, screen_missing, sparse,
                          beta_z, se_z, p, chi2)
    for js, g, obs, calls in _mask_blocks(st.lg, left):
        if g != last:
            refits, last = _Refits(st, fits, g), g
        null = _called_null(st, fits, refits, g, obs, crossfit, rel, kappa_floor)
        if null is None:
            failed = True
            continue
        Q, a, root, weighted, factor = null
        n, q = Q.shape
        mean, sd = st.lg.mean[js], st.lg.sd[js]
        z = calls - mean[:, None]
        w = z * root
        w -= (w @ weighted) @ weighted.T
        J = np.einsum("ij,ij->i", w, w)
        cu = z @ Q
        zz = np.einsum("ij,ij->i", z, z)
        z -= cu @ Q.T
        rss = np.einsum("ij,ij->i", z, z)
        V = factor * rss / (n - q)
        if q > 1:
            af = _allele_probabilities(cu, zz, Q, mean, np.ones(js.size))
            pi = 2 * af * (1 - af)
            variance = pi @ (a * a)
            V *= variance / pi.mean(axis=1)
            U = (calls - 2 * af) @ a
        else:
            U = z @ a
            V *= a @ a
            variance = (a @ a) * sd**2
        tiny = np.finfo(float).eps * zz
        ok = (rss > tiny) & (J > tiny * np.mean(root**2)) & (V > 0)
        beta_z[js[ok]] = sd[ok] * U[ok] / J[ok]
        se_z[js[ok]] = sd[ok] * np.sqrt(V[ok] / lam) / J[ok]

        def spa(rows):
            codes = np.empty(rows.size, dtype=np.int8)
            ratio = lam * variance[rows] / V[rows]
            if q > 1:
                probs = af[rows]
                raw = U[rows] + (2 * probs) @ a
                out = _binomial_spa(raw, a, probs, np.ones_like(probs, dtype=bool), 0.,
                                    variance=variance[rows], var_ratio=ratio, two_sided=two_sided,
                                    n_threads=n_threads, status=codes)
            else:
                freq = np.column_stack([(calls[rows] == k).mean(axis=1) for k in range(3)])
                out = spa_pvalue(U[rows], a, np.broadcast_to(np.arange(3.), freq.shape), freq,
                                 var_ratio=ratio, two_sided=two_sided, n_threads=n_threads, _status=codes)
            status[js[rows]] = codes
            return out

        normal = np.full(js.size, np.nan)
        normal[ok] = lam * U[ok]**2 / V[ok]
        exact = sparse.select(mean, st.y_raw[obs], ok, lambda rows: calls[rows])
        p[js], chi2[js], count = _saddlepoint_tails(normal, threshold, spa, exact=exact)
        n_spa += count
    return n_spa, failed


def _conditional_logp(calls, y, cases, doubled):
    """Case labels sampled without replacement given all three call counts.

    For i heterozygotes and j minor homozygotes in the smaller arm of size d,
    mass is proportional to C(n1,i) C(n2,j) C(n0,d-i-j). Accumulate log
    ratios of neighbouring binomial coefficients to avoid subtracting
    log-factorials of biobank-sized counts. Integer distances retain ties.
    """
    n = y.size
    d = min(cases, n - cases)
    out = np.full(calls.shape[0], np.nan)
    # At most 65,536 cells per site and 512 KiB of shared scratch.
    zero = np.empty(min(d + 1, 65536))
    for r in range(calls.shape[0]):
        het = hom = observed = 0
        for k in range(n):
            x = int(calls[r, k])
            het += x == 1
            hom += x == 2
            if (y[k] == 1) == (cases == d):
                observed += x
        if het + 2 * hom > n:
            hom, observed = n - het - hom, 2 * d - observed
        n0 = n - het - hom
        if (min(het, d) + 1) * (min(hom, d) + 1) > 65536:
            continue
        shift = d * (het + 2 * hom)
        delta = n * observed - shift
        if delta == 0:
            out[r] = 0.
            continue
        first = max(0, d - n0)
        zero[first] = 0.
        for k in range(first, min(het + hom, d)):
            zero[k + 1] = zero[k] + np.log((d - k) / (n0 - d + k + 1))
        total = tail = -np.inf
        li = 0.
        for i in range(min(het, d) + 1):
            if i:
                li += np.log((het - i + 1) / i)
            lj = 0.
            for j in range(min(hom, d - i) + 1):
                if j:
                    lj += np.log((hom - j + 1) / j)
                if i + j < first:
                    continue
                mass = li + lj + zero[i + j]
                total = np.logaddexp(total, mass)
                val = n * (i + 2 * j) - shift
                own = val >= delta if delta > 0 else val <= delta
                include = own if doubled else abs(val) >= abs(delta)
                if include:
                    tail = np.logaddexp(tail, mass)
        out[r] = min(0., tail - total + (np.log(2.) if doubled else 0.))
    return out


if HAS_NUMBA:
    from numba import njit
    _conditional_logp = njit(cache=True)(_conditional_logp)


def _is_sparse(mean, n, cases):
    """At most 50 minor alleles, or five expected in the smaller arm."""
    mac = np.rint(n * np.minimum(mean, 2 - mean))
    return (mac <= 50) | (mac * np.minimum(cases, n - cases) <= 5 * n)


class SparseTails:
    """Track exact and approximate sparse tests across groups and call masks."""

    def __init__(self, st, fits, lam, rel, extra, threshold, two_sided):
        # Exact tests permute case labels. Unmodelled ancestry or relatives
        # break that well below the "strong" flag, but show in the z-score of
        # step 1's structure test. Without one, require no polygenic signal.
        structure = extra.get("structure", {})
        z = structure.get("z", np.nan)
        exchangeable = (z <= 3 if np.isfinite(z)
                        else extra.get("h2", 0.) <= 1e-4 and fits.offset_sd == 0)
        self.exact = (np.isfinite(threshold) and lam == 1 and rel is None and "relatedness" not in extra
                      and not structure.get("strong") and exchangeable and st.X_raw.shape[1] == 1
                      and (st.w is None or np.ptp(st.w) == 0))
        self.doubled = two_sided == "doubled"
        self.n_exact = self.n_approx = 0

    def select(self, mean, y, valid, read):
        n = y.size
        cases = int(y.sum())
        sparse = valid & _is_sparse(mean, n, cases)
        if not self.exact:
            self.n_approx += int(sparse.sum())
            return None
        rows = np.flatnonzero(sparse)
        if not rows.size:
            return None
        log_p = np.empty(rows.size)
        tile = max(1, (4 * 1024**2) // n)
        for start in range(0, rows.size, tile):
            s = slice(start, start + tile)
            log_p[s] = _conditional_logp(np.ascontiguousarray(read(rows[s])), y, cases, self.doubled)
        ok = np.isfinite(log_p)
        self.n_exact += int(ok.sum())
        self.n_approx += int((~ok).sum())
        return rows[ok], log_p[ok]
