# Compare la traînée de pression, le sillage Cobra et la décomposition XFOIL.
import numpy as np
from outils_communs.parametres import CHORD, REGIMES
from outils_communs.style_graphiques import figure, sauver, courbe, mesures, charge, ajouter_ecarts


# 1. Traînée de pression
def pression(coeff):
    charge(coeff, 'Cdp', 'Pressure drag', r'$C_{d,p}$ [-]')


# 2. Sillage et décomposition numérique de la traînée
def trainee(cobra, profil):
    ax = figure('Mean wake at 0 deg', r'$u/U_\infty$ [-]', 'y/c [-]')
    t = profil.assign(y_c = profil.y / CHORD)
    ligne, = ax.plot(t.rapport, t.y_c, 'o-', ms = 7, label = '12 wake traverses')
    ajouter_ecarts(ax, t, 'rapport', 'y_c', ligne.get_color(), horizontal=True)
    ax.axvline(1, ls = '--', color = '0.4', label = 'Freestream')
    sauver('08_sillage')
    xf = courbe(REGIMES[1])
    ax = figure('Section drag at high Reynolds number', '2D angle [deg]', r'$C_d$ [-]', (10, 7))
    ax.plot(xf.Alpha, xf.Cd, label = 'XFOIL total drag')
    ax.plot(xf.Alpha, xf.Cdp, '--', label = 'XFOIL pressure drag')
    frottement = (xf.Cd - xf.Cdp).where(xf.Cd >= xf.Cdp)
    ax.plot(xf.Alpha, frottement, ':', label = 'Estimated skin-friction drag (Cd-Cdp)')
    incoherents = xf.Cdp > xf.Cd
    if incoherents.any():
        ax.plot(xf.Alpha[incoherents], xf.Cdp[incoherents], 'rx', label = 'Inconsistent drag decomposition')
    mesures(ax, cobra, 'angle', 'Cd', 'green', '*', f'Cobra, Re = {cobra.Re.item():.0f}')
    sauver('08_trainee')
