"""Gaussian tangent likelihood simulations and diagnostics for the local posterior."""
import numpy as np
from scipy.linalg import qr
from scipy.special import ndtri
from scipy.stats import beta, norm, rankdata

N_SIM = 50_000


def polygons(bounds, require_nonphantom):
    w, a = bounds
    corners = np.array([[w[0], a[0]], [w[1], a[0]], [w[1], a[1]], [w[0], a[1]]])
    if not require_nonphantom:
        return corners
    for normal in (np.array([1, 0]), np.array([1, 1])):
        out = []
        for start, end in zip(corners, np.roll(corners, -1, axis=0), strict=True):
            da, db = 1 + normal @ start, 1 + normal @ end
            if da >= 0:
                out.append(start)
            if da * db < 0:
                out.append(start + (end - start) * (da / (da - db)))
        corners = np.asarray(out)
    return corners


def metric_distance(points, polygon, metric):
    """Exact-on-the-tangent-model squared distance to a convex polygon."""
    distance = np.full(len(points), np.inf)
    inside = np.ones(len(points), dtype=bool)
    for a, b in zip(polygon, np.roll(polygon, -1, axis=0), strict=True):
        edge = b - a
        dx = points - a
        inside &= edge[0] * dx[:, 1] - edge[1] * dx[:, 0] >= -1e-13
        t = np.clip((dx @ metric @ edge) / (edge @ metric @ edge), 0., 1.)
        r = dx - t[:, None] * edge
        distance = np.minimum(distance, np.einsum("ni,ij,nj->n", r, metric, r))
    return np.where(inside, 0., distance)


def diagnostics(draws):
    """Rank-normalized split and folded split R-hat, with iid design ESS."""
    n = draws.shape[1] // 2
    split = np.concatenate([draws[:, :n], draws[:, n:2*n]], axis=0)
    def rank_rhat(data):
        ranks = rankdata(data, axis=None).reshape(data.shape)
        scores = ndtri((ranks - .375) / (ranks.size + .25))
        within = np.mean(scores.var(axis=1, ddof=1))
        between = n * scores.mean(axis=1).var(ddof=1)
        return float(np.sqrt((n-1)/n + between/(n*within)))
    def bulk_ess(data):
        ranks = rankdata(data, axis=None).reshape(data.shape)
        z = ndtri((ranks - .375) / (ranks.size + .25))
        centered = z - z.mean(axis=1, keepdims=True)
        fft = np.fft.rfft(centered, n=2*n, axis=1)
        acov = np.fft.irfft(abs(fft)**2, axis=1)[:, :n].mean(axis=0)/n
        w = acov[0] * n/(n-1)
        vp = w*(n-1)/n + z.mean(axis=1).var(ddof=1)
        rho = 1 - (w-acov)/vp
        rho[0] = 1
        pairs = rho[:2*(n//2)].reshape(-1, 2).sum(axis=1)
        first_negative = np.flatnonzero(pairs < 0)
        k = int(first_negative[0]) if len(first_negative) else len(pairs)
        tau = max(1., 2*np.minimum.accumulate(pairs[:k]).sum() - 1.)
        return float(z.size / tau)
    rh = np.array([max(rank_rhat(x), rank_rhat(abs(x - np.median(x)))) for x in split.transpose(2, 0, 1)])
    ess = [bulk_ess(x) for x in split.transpose(2, 0, 1)]
    return {"rank_folded_split_rhat": rh.tolist(), "rank_folded_split_rhat_max": float(rh.max()),
            "bulk_ess": ess, "iid_draw_count": int(draws.shape[0] * draws.shape[1])}


def local_posterior(center, scale, jac, bounds, restricted, seed):
    covariance = np.linalg.inv(jac.T @ jac)
    rng = np.random.default_rng(seed)
    factors = np.linalg.cholesky(covariance)
    chains = []
    for _ in range(4):
        good = []
        for _ in range(30):
            sample = center + (rng.normal(size=(5000, len(center))) @ factors.T) * scale
            keep = ((sample >= bounds[:, 0]) & (sample <= bounds[:, 1])).all(axis=1)
            if restricted:
                keep &= (sample[:, 7] >= -1) & (sample[:, 7] + sample[:, 8] >= -1)
            good.extend(sample[keep])
            if len(good) >= 1400:
                break
        if len(good) < 1400:
            raise ArithmeticError("Insufficient local rejection draws")
        chains.append(good[:1400])
    draws = np.asarray(chains)
    result = diagnostics(draws)
    result["w0_wa_quantiles_16_50_84"] = np.quantile(draws[:, :, 7:], [.16, .5, .84], axis=(0,1)).tolist()
    return result


def linear_calibration(like, grid):
    from cosmo import base_details, to_pieces
    sn, cmb, rsd, prior = [grid[k] for k in ("sn", "cmb", "rsd", "prior")]
    center = np.asarray(grid["nonphantom"]["theta"])
    _, scale, bounds = base_details("CPL", prior)
    def residual(x):
        parts, _ = like.evaluate("CPL", tuple(x))
        return np.concatenate(to_pieces(parts, sn, cmb, rsd))
    r = residual(center)
    steps = np.diag(scale * .035)
    jac = np.column_stack([(residual(center+step)-r)/.035 for step in steps])
    nuisance, _ = qr(jac[:,:7], mode="economic")
    dark = jac[:, 7:] - nuisance @ (nuisance.T @ jac[:,7:])
    dark /= scale[7:]
    metric = dark.T @ dark
    covariance = np.linalg.inv(metric)
    rng = np.random.default_rng(160206)
    fluctuations = rng.multivariate_normal(np.zeros(2), covariance, size=N_SIM)
    nonphantom = polygons(bounds[7:], True)
    unrestricted = polygons(bounds[7:], False)
    out = {}
    for label, null in {"constrained_fit": center[7:], "Lambda_corner": np.array([-1., 0.])}.items():
        estimate = null + fluctuations
        simulated = metric_distance(estimate, nonphantom, metric) - metric_distance(estimate, unrestricted, metric)
        count = int((simulated >= max(grid["q"], 0.)).sum())
        p = (count + 1)/(N_SIM+1)
        lo = float(beta.ppf(.025, count, N_SIM-count+1)) if count else 0.
        hi = float(beta.ppf(.975, count+1, N_SIM-count)) if count < N_SIM else 1.
        out[label] = {"q95": float(np.quantile(simulated, .95)), "count": count, "simulations": N_SIM,
                      "p": p, "p_binomial_95": [lo, hi], "z_one_sided": max(0., float(norm.isf(p)))}
    return {"simulation": {"z": max(v["z_one_sided"] for v in out.values()),
                           "null_scenarios": out, "w_covariance": covariance.tolist()},
            "diagnostics_local_iid": local_posterior(np.asarray(grid["CPL"]["theta"]), scale, jac, bounds,
                                                      False, seed=163000)}
