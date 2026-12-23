"""Small statistical helpers: binomial intervals, ratios, trend models, decomposition."""
import warnings

import numpy as np
import statsmodels.api as sm
from scipy import stats

Z = stats.norm.ppf(0.975)
warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', message='.*link.*')
warnings.filterwarnings('ignore', category=RuntimeWarning)


def wilson(y, n):
    """Wilson score interval for a binomial proportion; returns (p, lo, hi)."""
    if n == 0:
        return (np.nan, np.nan, np.nan)
    p = y / n
    den = 1 + Z ** 2 / n
    centre = (p + Z ** 2 / (2 * n)) / den
    half = Z * np.sqrt(p * (1 - p) / n + Z ** 2 / (4 * n ** 2)) / den
    return (p, max(0.0, centre - half), min(1.0, centre + half))


def rr(y1, n1, y2, n2):
    """Ratio p2/p1 with a log-scale (Katz) interval; returns (rr, lo, hi, se_log)."""
    r = (y2 / n2) / (y1 / n1)
    se = np.sqrt(1 / y1 - 1 / n1 + 1 / y2 - 1 / n2)
    return (r, r * np.exp(-Z * se), r * np.exp(Z * se), se)


def ratio_of_ratios(a, b):
    """Ratio of two independent rate ratios given (rr, lo, hi, se_log) tuples."""
    r = a[0] / b[0]
    se = np.sqrt(a[3] ** 2 + b[3] ** 2)
    return (r, r * np.exp(-Z * se), r * np.exp(Z * se), se)


def _fit(y, n, X):
    """Quasi-binomial log-link fit: scale = Pearson chi-square / residual df, floored at 1."""
    endog = np.column_stack([y, n - y])
    m = sm.GLM(endog, X, family=sm.families.Binomial(link=sm.families.links.Log()))
    start = np.zeros(X.shape[1])
    start[0] = np.log(y.sum() / n.sum())
    f = m.fit(start_params=start)
    phi = max(1.0, float(f.pearson_chi2 / f.df_resid))
    f = m.fit(start_params=f.params, scale=phi)
    f.phi_raw = float(f.pearson_chi2 / f.df_resid)
    return f


def loglinear_trend(years, y, n):
    """Quasi-binomial log-linear trend; annual percent change with 95% CI."""
    t = np.asarray(years, float) - np.min(years)
    X = sm.add_constant(t)
    f = _fit(np.asarray(y, float), np.asarray(n, float), X)
    b, se = f.params[1], f.bse[1]
    r = np.asarray(f.resid_pearson)
    ac1 = float(np.corrcoef(r[:-1], r[1:])[0, 1])
    return dict(resid_lag1_autocorrelation=ac1, apc=100 * (np.exp(b) - 1), lo=100 * (np.exp(b - Z * se) - 1),
                hi=100 * (np.exp(b + Z * se) - 1), dispersion=f.phi_raw,
                deviance=float(f.deviance), df=int(f.df_resid))


def _seg_design(t, k):
    return np.column_stack([np.ones_like(t), t, np.clip(t - k, 0, None)])


def segmented_trend(years, y, n, min_seg=4, n_boot=999, seed=20260731):
    """One-joinpoint log-binomial model with grid search over the joinpoint.

    The sup-likelihood-ratio statistic is referred to a parametric bootstrap
    distribution simulated under the fitted no-joinpoint model, which accounts
    for the search over candidate joinpoints. Segment APCs and their 95% CIs
    use the delta method with the quasi-binomial scale of the selected model,
    conditional on the selected joinpoint.
    """
    years = np.asarray(years)
    t = (years - years.min()).astype(float)
    y = np.asarray(y, float)
    n = np.asarray(n, float)
    cand = [k for k in t if k >= min_seg - 1 and k <= t.max() - (min_seg - 1)]

    def sup_lr(yy):
        X0 = sm.add_constant(t)
        f0 = sm.GLM(np.column_stack([yy, n - yy]), X0,
                    family=sm.families.Binomial(link=sm.families.links.Log())).fit(
            start_params=[np.log(yy.sum() / n.sum()), 0.0])
        best = (np.inf, None, None)
        for k in cand:
            X1 = _seg_design(t, k)
            try:
                f1 = sm.GLM(np.column_stack([yy, n - yy]), X1,
                            family=sm.families.Binomial(link=sm.families.links.Log())).fit(
                    start_params=[np.log(yy.sum() / n.sum()), 0.0, 0.0])
            except Exception:
                continue
            if f1.deviance < best[0]:
                best = (f1.deviance, k, f1)
        return f0.deviance - best[0], best[1], f0, best[2]

    stat, k_hat, f0, f1 = sup_lr(y)
    rng = np.random.default_rng(seed)
    p0 = f0.fittedvalues
    null = []
    for _ in range(n_boot):
        ys = rng.binomial(n.astype(int), p0).astype(float)
        null.append(sup_lr(ys)[0])
    null = np.asarray(null)
    p_boot = (1 + np.sum(null >= stat)) / (n_boot + 1)
    # refit selected model with quasi-binomial scale for interval estimates
    X1 = _seg_design(t, k_hat)
    fq = _fit(y, n, X1)
    cov = fq.cov_params()
    b1, b2 = fq.params[1], fq.params[1] + fq.params[2]
    se1 = np.sqrt(cov[1, 1])
    se2 = np.sqrt(cov[1, 1] + cov[2, 2] + 2 * cov[1, 2])
    apc = lambda b, s: (100 * (np.exp(b) - 1), 100 * (np.exp(b - Z * s) - 1), 100 * (np.exp(b + Z * s) - 1))
    return dict(fitted_pct=[float(v) for v in 100 * fq.fittedvalues], joinpoint=int(years.min() + k_hat), lr_stat=float(stat), p_bootstrap=float(p_boot),
                n_boot=n_boot, dispersion=fq.phi_raw,
                seg1=dict(zip(['apc', 'lo', 'hi'], apc(b1, se1)), years=[int(years.min()), int(years.min() + k_hat)]),
                seg2=dict(zip(['apc', 'lo', 'hi'], apc(b2, se2)), years=[int(years.min() + k_hat), int(years.max())]))


def kitagawa(n1, y1, n2, y2):
    """Symmetric (Kitagawa 1955) two-factor decomposition of a difference in proportions.

    n*, y*: arrays over strata of denominators and events in periods 1 and 2.
    Composition uses the average of the two periods' stratum proportions as
    weights; the within-stratum component uses the average stratum shares.
    The two components sum exactly to the observed difference.
    """
    n1, y1, n2, y2 = (np.asarray(a, float) for a in (n1, y1, n2, y2))
    w1, w2 = n1 / n1.sum(), n2 / n2.sum()
    p1 = np.divide(y1, n1, out=np.zeros_like(y1), where=n1 > 0)
    p2 = np.divide(y2, n2, out=np.zeros_like(y2), where=n2 > 0)
    comp = np.sum((w2 - w1) * (p1 + p2) / 2)
    within = np.sum((w1 + w2) / 2 * (p2 - p1))
    total = y2.sum() / n2.sum() - y1.sum() / n1.sum()
    return dict(P1=y1.sum() / n1.sum(), P2=y2.sum() / n2.sum(), total=total,
                composition=comp, within=within,
                share_composition=comp / total if total != 0 else np.nan,
                by_stratum_comp=(w2 - w1) * (p1 + p2) / 2,
                by_stratum_within=(w1 + w2) / 2 * (p2 - p1))


def kitagawa_bootstrap(n1, y1, n2, y2, B=2000, seed=20260731):
    """Parametric bootstrap: multinomial stratum counts, binomial events within strata."""
    rng = np.random.default_rng(seed)
    n1, y1, n2, y2 = (np.asarray(a, float) for a in (n1, y1, n2, y2))
    p1 = np.divide(y1, n1, out=np.zeros_like(y1), where=n1 > 0)
    p2 = np.divide(y2, n2, out=np.zeros_like(y2), where=n2 > 0)
    out = []
    for _ in range(B):
        m1 = rng.multinomial(int(n1.sum()), n1 / n1.sum())
        m2 = rng.multinomial(int(n2.sum()), n2 / n2.sum())
        e1 = rng.binomial(m1, p1)
        e2 = rng.binomial(m2, p2)
        k = kitagawa(m1, e1, m2, e2)
        out.append((k['total'], k['composition'], k['within'], k['share_composition']))
    out = np.asarray(out)
    q = lambda c: (float(np.percentile(out[:, c], 2.5)), float(np.percentile(out[:, c], 97.5)))
    return dict(total=q(0), composition=q(1), within=q(2), share_composition=q(3), B=B)


def loglinear_trend_hac(years, y, n, maxlags=1):
    """Log-binomial linear trend with heteroscedasticity- and autocorrelation-consistent
    (Newey-West) standard errors, as a check on the quasi-binomial interval when
    residuals are serially correlated."""
    t = np.asarray(years, float) - np.min(years)
    X = sm.add_constant(t)
    y = np.asarray(y, float)
    n = np.asarray(n, float)
    m = sm.GLM(np.column_stack([y, n - y]), X, family=sm.families.Binomial(link=sm.families.links.Log()))
    f = m.fit(start_params=[np.log(y.sum() / n.sum()), 0.0], cov_type='HAC',
              cov_kwds=dict(maxlags=maxlags))
    b, se = f.params[1], f.bse[1]
    return dict(apc=100 * (np.exp(b) - 1), lo=100 * (np.exp(b - Z * se) - 1),
                hi=100 * (np.exp(b + Z * se) - 1), maxlags=maxlags)


def direct_standardised(y, n, w):
    """Directly standardised proportion sum(w*y/n) with a normal-approximation
    variance sum(w^2 p(1-p)/n); returns (p, se)."""
    y, n, w = (np.asarray(a, float) for a in (y, n, w))
    w = w / w.sum()
    p = y / n
    return float(np.sum(w * p)), float(np.sqrt(np.sum(w ** 2 * p * (1 - p) / n)))


def ratio_from_se(p1, se1, p2, se2):
    """Ratio p2/p1 with a delta-method log-scale interval."""
    r = p2 / p1
    s = np.sqrt((se1 / p1) ** 2 + (se2 / p2) ** 2)
    return (r, r * np.exp(-Z * s), r * np.exp(Z * s), s)
