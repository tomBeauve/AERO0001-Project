# Compare les distributions de pression et le moment au quart de corde.
import numpy as np
from outils_communs.parametres import REGIMES, ANGLES
from etape_02_approche_theorique_numerique.c_xfoil import read_polar, read_cp
from etape_02_approche_theorique_numerique.b_hess_smith import panel_geometry, solve_panel
from outils_communs.style_graphiques import figure, sauver, mesures, charge


# 1. Distributions de pression sur les deux faces
def pressions(coeff, cp):
    for r in REGIMES:
        polaire = read_polar(r)
        for angle in ANGLES:
            t = cp[(cp.regime == r) & (cp.angle == angle)]
            eff = coeff.loc[(coeff.regime == r) & (coeff.angle == angle), 'eff'].item()
            titre = f'Re = {r} | {angle} deg geometric | {eff:.2f} deg effective'
            if angle == 20:
                titre += ' (LLT extrapolation)'
            ax = figure(titre, 'x/c [-]', r'$C_p$ [-]', (10, 7))
            # Les Cp proviennent de la simulation propre la plus proche sur la grille.
            calcul = eff
            xf_angle, xf = read_cp(r, eff)
            if abs(xf_angle - eff) <= 0.250001:
                calcul = xf_angle
                ax.plot(xf.x, xf.Cp, label = f'Viscous XFOIL {calcul:g} deg')
                bord = int(xf.x.argmin())
                for face, cle in [(xf.iloc[:bord + 1], 'Top_Xtr'), (xf.iloc[bord:], 'Bot_Xtr')]:
                    xtr = np.interp(calcul, polaire.Alpha, polaire[cle])
                    face = face.sort_values('x')
                    if face.x.min() <= xtr < 1 and xtr <= face.x.max():
                        label = 'Transition' if calcul in polaire.Alpha.values else 'Interpolated transition'
                        if label in ax.get_legend_handles_labels()[1]:
                            label = None
                        ax.plot(xtr, np.interp(xtr, face.x, face.Cp), 'kD', mfc = 'white', label = label)
            p = solve_panel(panel_geometry(), calcul)
            ax.plot(p['x_c'], p['cp'], '--', color = '0.3', label = f'Hess-Smith {calcul:.2f} deg')
            mesures(ax, t[t.y >= 0], 'x', 'Cp', '#a42e38', 'o', 'Measured upper surface')
            mesures(ax, t[t.y < 0], 'x', 'Cp', '#d08000', 's', 'Measured lower surface')
            ax.invert_yaxis()
            sauver(f'05_cp_{r}_{angle:02d}')


# 2. Moment au quart de corde
def moment(coeff):
    charge(coeff, 'Cm', 'Quarter-chord pitching moment', r'$C_{m,c/4}$ [-]')
