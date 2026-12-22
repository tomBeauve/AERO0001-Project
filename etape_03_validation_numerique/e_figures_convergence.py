# Mise en forme des figures de convergence XFOIL et LLT, séparée
# des calculs numériques : changer les titres, couleurs ou polices ici
# ne périme pas les tableaux de convergence ni les simulations en cache.
import os
import numpy as np
import matplotlib.pyplot as plt
from outils_communs.parametres import REGIMES, PANNEAUX_XFOIL, ITER_XFOIL, ITER_RELANCE, MODES
from etape_02_approche_theorique_numerique.c_xfoil import grille
from outils_communs.style_graphiques import figure, sauver, COULEURS, DOSSIER_FIGURES


# 1. Figures de justification des choix
# La référence 360 est un maillage fin de comparaison, pas une solution exacte.
def graphes_xfoil(maillage, iteration):
    from etape_03_validation_numerique.b_convergence_xfoil_visqueux import (
        ALPHA_TEST, REFERENCE, SEUIL_MAILLAGE, GRANDEURS, ETAPES, NOMS)
    os.makedirs(DOSSIER_FIGURES, exist_ok=True)
    # Deux images autonomes avec des axes identiques pour comparer les Reynolds.
    ecart_max = maillage[[c + '_erreur_pct' for c in GRANDEURS]].max().max()
    limite_y = max(2, 1.08 * ecart_max)
    for regime, nom in zip(REGIMES, NOMS):
        label_re = f'Re = {int(float(regime)):,}'.replace(',', ' ')
        ax = figure(f'Mesh convergence | {label_re}\n{ALPHA_TEST:g} deg - reference: {REFERENCE} panels',
                    'Number of panels', 'Relative difference (%)', (8, 6))
        t = maillage[maillage.Re == int(float(regime))]
        for c, marque, couleur, label in [('Cl', 'o', '#006ea6', r'$C_l$'), ('Cd', 's', '#006f52', r'$C_d$'), ('Cdp', '^', '#c24a16', r'$C_{d,p}$')]:
            ax.plot(t.N, t[c + '_erreur_pct'], marker=marque, color=couleur, label=label)
        ax.axhline(SEUIL_MAILLAGE, ls='--', color='0.3', label='1% threshold')
        ax.axvline(PANNEAUX_XFOIL, ls=':', color='0.35', label=f'{PANNEAUX_XFOIL} panels')
        # Graduations choisies pour limiter la densité sur l'axe du maillage.
        ax.set_xticks([100, 160, 240, 320, 360]) # Modifier la liste pour personnaliser
        ax.set_xlim(maillage.N.min() - 13, maillage.N.max() + 13)
        ax.set_ylim(-0.3, limite_y)
        sauver(nom[:-4], colonnes=3)
    # Retirer uniquement l'ancienne image combinée, remplacée par les deux PNG.
    ancien = os.path.join(DOSSIER_FIGURES, '11_xfoil_convergence.png')
    if os.path.isfile(ancien):
        os.remove(ancien)

    ax = figure('XFOIL solver convergence', 'Solver configuration', "Number of converged angles", (11, 6))
    positions = np.arange(len(ETAPES))
    ax.set_axisbelow(True)
    for i, (r, couleur) in enumerate(zip(REGIMES, COULEURS)):
        t = iteration[iteration.Re == int(float(r))].set_index('maximum').loc[ETAPES]
        label = f'Re = {int(float(r)):,}'.replace(',', ' ')
        barres = ax.bar(positions + (i - 0.5) * 0.36, t.converges, width=0.36, color=couleur, label=label, zorder=3)
        ax.bar_label(barres, padding=4, fontsize=18, zorder=4, bbox=dict(facecolor='white', edgecolor='none', pad=0.4))
    ax.axhline(len(grille()), ls='--', color='0.3', label=f'{len(grille())} expected points', zorder=2)
    ax.set_xticks(positions, [str(ITER_XFOIL), str(ITER_RELANCE), f'{ITER_RELANCE} + VACC = 0\n(targeted retries)'])
    ax.set_ylim(0, len(grille()) + 6)
    # Les graduations sur deux lignes exigent davantage d'espace pour la légende.
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.34), ncol=3, fontsize=18)
    plt.tight_layout()
    plt.savefig(os.path.join(DOSSIER_FIGURES, NOMS[-1]), dpi=300, bbox_inches='tight')
    plt.close(ax.figure)


# 2. Figure de convergence : erreur relative en échelle logarithmique
def graphe_llt(table):
    from etape_03_validation_numerique.c_convergence_llt import (
        ALPHA_TEST, REFERENCE, SEUIL_LLT, NOMBRES, NOM_FIGURE)
    ax = figure(f'LLT convergence at {ALPHA_TEST:g} deg - reference: {REFERENCE} modes',
                'Number of odd modes', r'Relative error in $\alpha_i$ (%)', (9, 6))
    for regime, couleur in zip(REGIMES, COULEURS):
        t = table[(table.Re == int(float(regime))) & (table.erreur_pct > 0)]
        label = f'Re = {int(float(regime)):,}'.replace(',', ' ')
        ax.semilogy(t.N_modes, t.erreur_pct, 'o-', color=couleur, label=label)
    # L'erreur à 60 modes est nulle par définition; log(0) n'est pas tracé.
    ax.axhline(SEUIL_LLT, ls='--', color='0.3', label='0.001% threshold')
    ax.axvline(MODES, ls=':', color='0.35', label=f'{MODES} selected modes')
    ax.set_xticks([n for n in NOMBRES if n != REFERENCE])
    ax.grid(True, which='major', alpha=0.25)
    sauver(NOM_FIGURE[:-4])


