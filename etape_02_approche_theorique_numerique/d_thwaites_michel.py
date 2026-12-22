# La vitesse issue de Hess-Smith alimente la méthode de Thwaites.
# Le critère de Michel indique une transition uniquement en écoulement attaché.
from functools import lru_cache
import numpy as np
from etape_02_approche_theorique_numerique.b_hess_smith import solve_panel, panel_geometry


# 1. Seuil de séparation laminaire du chapitre 8
roots = np.roots([1.402, 0.22 + 1.402 * 0.107 + 0.018, 0.22 * 0.107])
LAMBDA_SEP = float(roots[(roots > -0.1) & (roots < 0)][0])


# 2. Distance curviligne depuis le point où la vitesse change de signe
@lru_cache(maxsize=None)
def inviscid_branches(angle):
    result = solve_panel(panel_geometry(), angle)
    x, y, v = result["x_c"], result["y_c"], result["vt"]
    s = np.r_[0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))]

    candidates = np.flatnonzero(v[:-1] * v[1:] < 0)
    k = candidates[np.argmin(np.abs(x[candidates]))]
    s0 = s[k] - v[k] * (s[k + 1] - s[k]) / (v[k + 1] - v[k])
    x0 = np.interp(s0, s, x)

    branches = [("lower", np.arange(k, -1, -1)),
                ("upper", np.arange(k + 1, len(s)))]
    return {side: (np.r_[0, np.abs(s[idx] - s0)],
                   np.r_[0, np.abs(v[idx])], np.r_[x0, x[idx]])
            for side, idx in branches}


# 3. Interpolation du premier franchissement du seuil
def first_crossing(distance, x, criterion):
    hits = np.flatnonzero(criterion[1:] >= 0) + 1
    if not len(hits):
        return np.nan, np.inf
    i = hits[0]

    if not np.isfinite(criterion[i - 1]) or criterion[i - 1] >= 0:
        return x[i], distance[i]
    f = -criterion[i - 1] / (criterion[i] - criterion[i - 1])
    return (x[i - 1] + f * (x[i] - x[i - 1]),
            distance[i - 1] + f * (distance[i] - distance[i - 1]))


# 4. Intégrale de Ue^5 et test de Michel avant séparation
def thwaites(angle, reynolds):
    for side, (distance, u, x) in inviscid_branches(float(angle)).items():
        # Intégration exacte entre deux vitesses interpolées linéairement.
        u0, u1 = u[:-1], u[1:]
        mean_u5 = sum(u1**j * u0**(5 - j) for j in range(6)) / 6
        integral = np.r_[0, np.cumsum(np.diff(distance) * mean_u5)]
        theta2 = np.divide(0.45 * integral, reynolds * u**6,
                           out=np.zeros_like(u), where=u > 0)
        lam = reynolds * theta2 * np.gradient(u, distance)
        x_sep, s_sep = first_crossing(distance, x, LAMBDA_SEP - lam)

        # Le Reynolds local utilise la distance le long du contour.
        re_x = reynolds * u * distance
        re_theta = reynolds * u * np.sqrt(theta2)
        michel = np.full_like(u, -np.inf)
        valid = re_x > 0
        michel[valid] = re_theta[valid] - (
            1.174 * (1 + 22400 / re_x[valid]) * re_x[valid]**0.46)
        x_tr, s_tr = first_crossing(distance, x, michel)
        if s_tr >= s_sep:
            x_tr = np.nan # Critère hors de son domaine de validité.
        yield side, x_sep, x_tr


# 5. Zones de retour du fluide délimitées par les zéros de Cf
def zero_between(x0, x1, c0, c1):
    return x0 - c0 * (x1 - x0) / (c1 - c0)

def negative_regions(x, cf):
    negative = cf < 0
    starts = np.flatnonzero(negative & ~np.r_[False, negative[:-1]])
    ends = np.flatnonzero(negative & ~np.r_[negative[1:], False])
    for i, j in zip(starts, ends):
        sep = zero_between(x[i - 1], x[i], cf[i - 1], cf[i]) if i > 0 else np.nan
        reattach = (zero_between(x[j], x[j + 1], cf[j], cf[j + 1])
                    if j + 1 < len(x) else np.nan)
        yield sep, reattach
