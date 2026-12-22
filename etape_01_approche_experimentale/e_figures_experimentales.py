# Visualise le profil instrumenté et l'incidence induite calculée par la LLT.
from outils_communs.parametres import REGIMES, Z_TAPS, AR_EFF
from etape_02_approche_theorique_numerique.b_hess_smith import generate_naca0018
from outils_communs.style_graphiques import figure, sauver, COULEURS


# 1. Dispositif expérimental et incidence induite
def dispositif(coeff, cp):
    ax = figure(f'Pressure taps at z = {Z_TAPS:g} m', 'x/c', 'y/c', (10, 5))
    x, y = generate_naca0018()
    ax.plot(x, y, color = '#1f4e79', label = 'NACA0018')
    prises = cp.drop_duplicates('prise')
    haut = prises[prises.y >= 0]
    bas = prises[prises.y < 0]
    ax.scatter(haut.x, haut.y, color = '#d62728', marker = 'o', s = 49, label = 'Upper taps', zorder = 3)
    ax.scatter(bas.x, bas.y, color = '#ff7f0e', marker = 's', s = 49, label = 'Lower taps', zorder = 3)
    ax.axvline(0.25, color = '#2ca02c', ls = ':', label = 'Quarter chord')
    # Mêmes limites et proportions que la figure de Romain.
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.22, 0.22)
    ax.set_aspect('equal')
    sauver('01_profil', 2)

    ax = figure(f'Linear LLT correction (AR = {AR_EFF:g})', 'Geometric angle [deg]', 'Induced angle [deg]')
    for r, couleur in zip(REGIMES, COULEURS):
        t = coeff[coeff.regime == r].sort_values('angle')
        induit = t.induit
        non_nul = t.angle != 0
        rapport = (induit[non_nul] / t.angle[non_nul]).mean()
        ax.plot(t.angle, induit, color = couleur, label = rf'Re = {r}: $\alpha_i/\alpha$ = {rapport:.3f}')
    ax.axvspan(10, 20, color = '0.5', alpha = 0.12, label = 'High-angle caution')
    sauver('02_incidence')
