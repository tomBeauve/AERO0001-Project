# Le tourbillon de bout d'aile incline le vent aux prises de pression.
# La LLT linéaire calcule ce rapport local avant la projection des forces.
import numpy as np
from outils_communs.parametres import AR_EFF, Z_TAPS, SPAN, MODES
from etape_02_approche_theorique_numerique.c_xfoil import read_polar


# 1. Pente 2D en rad^-1 ajustée par le zéro du profil symétrique
def lift_slope(regime, alpha_max=5.0):
    df = read_polar(regime)
    lin_xf = df[(df["Alpha"] >= 0) & (df["Alpha"] <= alpha_max)]
    alpha = np.deg2rad(lin_xf["Alpha"].to_numpy())
    if np.count_nonzero(alpha) < 2:
        raise ValueError(f'Polaire insuffisante pour la pente de portance à Re = {regime}')
    return float(np.dot(alpha, lin_xf["Cl"]) / np.dot(alpha, alpha))


# 2. Décomposition de Fourier sur l'aile et son image
def solve_llt(a0, N_MODES=MODES):
    n_odd = 2 * np.arange(1, N_MODES + 1) - 1
    theta = np.linspace(np.pi / (2 * N_MODES), np.pi / 2, N_MODES)
    mu = a0 / (4.0 * AR_EFF)
    M = np.sin(np.outer(theta, n_odd)) * (
        np.sin(theta)[:, None] + mu * n_odd[None, :])
    A_per_rad = np.linalg.solve(M, mu * np.sin(theta))

    # La correction locale dépend de la hauteur des prises.
    theta0 = np.arccos(-Z_TAPS / SPAN)
    A_ratio = A_per_rad / A_per_rad[0]
    K_LOCAL_LLT = np.sum(n_odd * A_ratio *
                         np.sin(n_odd * theta0) / np.sin(theta0))

    alpha_i_per_alpha = A_per_rad[0] * K_LOCAL_LLT
    return n_odd, A_per_rad, alpha_i_per_alpha
