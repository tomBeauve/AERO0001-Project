# Compare les positions de transition et de séparation, puis les Cf locaux.
import numpy as np
from outils_communs.parametres import REGIMES
from etape_02_approche_theorique_numerique.c_xfoil import read_bl
from etape_02_approche_theorique_numerique.d_thwaites_michel import thwaites, negative_regions
from outils_communs.style_graphiques import figure, sauver, courbe, COULEURS


# 1. Couche limite et frottement
def couche():
    angles = np.arange(0, 20.01, 0.5)
    for face, nom, colonne in [('upper', 'Upper surface', 'Top_Xtr'), ('lower', 'Lower surface', 'Bot_Xtr')]:
        ax = figure(nom + ' | Boundary layer', '2D angle [deg]', 'Position x/c [-]', (10, 7))
        for r, couleur in zip(REGIMES, COULEURS):
            valeurs = [(sep, tr) for a in angles for cote, sep, tr in thwaites(a, float(r)) if cote == face]
            sep, tr = np.array(valeurs).T
            if r == REGIMES[0]:
                ax.plot(angles, sep, 'k--', label = 'Laminar separation (Thwaites)')
            if np.isfinite(tr).any():
                ax.plot(angles, tr, '^', color = couleur, label = f'Michel {r}')
            print(f'{nom}, Re = {r}, transitions attachées selon Michel = {np.isfinite(tr).sum()}/{len(angles)}')
            xf = courbe(r)
            ax.plot(xf.Alpha, xf[colonne], color = couleur, label = f'XFOIL transition {r}')
        ax.set_xlim(0, 20)
        sauver('07_' + face)

    ax = figure("Upper-surface skin friction at 0 deg", 'x/c [-]', r'$C_f$ [-]', (10, 7))
    ax.axhline(0, ls = ':', color = '0.3')
    # Indiquer les zéros de Cf réellement encadrés par les données, indépendamment
    # de la transition. Une limite inconnue n'est pas assimilée à un recollement.
    marqueurs = set()
    for r, couleur in zip(REGIMES, COULEURS):
        table = read_bl(r, 0)
        haut = table[table.side == 'upper'].sort_values('x')
        x, cf = haut.x.to_numpy(), haut.Cf.to_numpy()
        if len(x) < 30 or not np.isfinite(cf).all() or not np.allclose(haut.Re, float(r)) or not np.allclose(haut.Alpha, 0):
            raise ValueError(f'Profil de frottement incohérent pour Re = {r}')
        tr = haut.Xtr.iloc[0]
        ax.plot(x[x >= 0.30], cf[x >= 0.30], color = couleur, label = f'Re = {r}')
        if x.min() <= tr < 1 and tr <= x.max():
            ax.plot(tr, np.interp(tr, x, cf), 'D', color = couleur, mfc = 'white', ms = 8, zorder = 6, label = 'Transition' if 'Transition' not in marqueurs else None)
            marqueurs.add('Transition')
        for debut, fin in negative_regions(x, cf):
            print(f'Re = {r}, séparation à {debut:.4f}, transition à {tr:.4f}, recollement à {fin:.4f}')
            for position, symbole, label in [(debut, 'v', 'Separation'), (fin, '^', 'Reattachment')]:
                if np.isfinite(position):
                    ax.plot(position, 0, symbole, color = couleur, ms = 9, zorder = 7, label = label if label not in marqueurs else None)
                    marqueurs.add(label)
            if np.isfinite([debut, fin]).all():
                ax.axvspan(debut, fin, color = couleur, alpha = 0.12, label = 'Reverse flow' if 'Reverse flow' not in marqueurs else None)
                marqueurs.add('Reverse flow')
    sauver('07_frottement')
