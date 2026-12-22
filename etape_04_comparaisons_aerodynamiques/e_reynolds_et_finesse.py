# Compare les deux Reynolds par la finesse et la polaire de traînée.
from outils_communs.parametres import REGIMES
from outils_communs.style_graphiques import figure, sauver, courbe, COULEURS


# 1. Performances à Ncrit fixe
def performances():
    for nom in ['Efficiency', 'Drag polar']:
        finesse = nom == 'Efficiency'
        ax = figure(nom + ' | Viscous XFOIL', '2D angle [deg]' if finesse else r'$C_d$ [-]', r'$C_l/C_d$ [-]' if finesse else r'$C_l$ [-]')
        for r, couleur in zip(REGIMES, COULEURS):
            xf = courbe(r)
            if finesse:
                rapport = xf.Cl / xf.Cd.where(xf.Cd > 0)
                ax.plot(xf.Alpha, rapport, marker = '.', ms = 3, color = couleur, label = f'Re = {r}')
                i = rapport.idxmax()
                ax.plot(xf.Alpha[i], rapport[i], '*', ms = 12, color = couleur, label = f'Maximum: Re = {r}')
                print(f'Re = {r}, finesse maximale calculée = {rapport[i]:.2f} à {xf.Alpha[i]:g} deg')
            else:
                ax.plot(xf.Cd, xf.Cl, color = couleur, label = f'Re = {r}')
        sauver('09_finesse' if finesse else '09_polaire')
