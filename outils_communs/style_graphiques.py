# Style Matplotlib commun aux figures : police 18, PNG à 300 dpi et affichage
# sans réexécuter les calculs qui ont produit les images.
import os
from functools import lru_cache
import numpy as np
import matplotlib.pyplot as plt
from PIL import Image
from outils_communs.parametres import DOSSIER, REGIMES
from etape_02_approche_theorique_numerique.c_xfoil import read_polar, grille
from etape_02_approche_theorique_numerique.b_hess_smith import panel_geometry, solve_panel
from etape_02_approche_theorique_numerique.a_profil_mince import portance, moment


# 1. Présentation commune et sauvegarde dans graphes/
SEUIL_GRAPHIQUE = 0.02 # Fraction de l'amplitude de l'axe avant les barres
# Couleurs des Reynolds de Romain : faible Re en orange, haut Re en bleu.
COULEURS = ['#ff7f0e', '#1f77b4']
DOSSIER_FIGURES = os.path.join(DOSSIER, 'graphes')
plt.rcParams.update({'font.size': 18, 'axes.titlesize': 18, 'figure.titlesize': 18, 'legend.fontsize': 18, 'axes.labelsize': 18, 'xtick.labelsize': 18, 'ytick.labelsize': 18})

def figure(titre, x, y, taille = (8, 6)):
    plt.figure(figsize = taille)
    plt.xticks(fontsize = 18) # [0, 5, 10, 15, 20], fontsize = 18
    plt.yticks(fontsize = 18) # [0, 0.5, 1], fontsize = 18
    plt.xlabel(x, fontsize = 18)
    plt.ylabel(y, fontsize = 18)
    plt.title(titre, fontsize = 18)
    plt.grid(True, alpha = 0.25)
    return plt.gca()

def sauver(nom, colonnes = 2):
    tracer_ecarts(plt.gca())
    plt.legend(loc = 'upper center', bbox_to_anchor = (0.5, -0.19), ncol = colonnes, fontsize = 18)
    plt.tight_layout()
    os.makedirs(DOSSIER_FIGURES, exist_ok=True)
    plt.savefig(os.path.join(DOSSIER_FIGURES, nom + '.png'), dpi = 300, bbox_inches = 'tight')
    plt.close()

def courbe(r):
    table = read_polar(r).set_index('Alpha')
    return table.reindex(grille()).reset_index()

def ecarts_visibles(ecarts, limites):
    ecarts = np.asarray(ecarts, dtype=float)
    amplitude = abs(limites[1] - limites[0])
    visible = np.isfinite(ecarts) & (ecarts > 0) & (ecarts >= SEUIL_GRAPHIQUE * amplitude)
    return np.where(visible, ecarts, np.nan)

def ajouter_ecarts(ax, table, x, y, couleur, horizontal=False):
    # Attendre toutes les courbes avant de déterminer l'amplitude de l'axe.
    if not hasattr(ax, '_ecarts_experimentaux'):
        ax._ecarts_experimentaux = []
    cle = x if horizontal else y
    ax._ecarts_experimentaux.append((table[x].to_numpy(), table[y].to_numpy(),
                                      table[cle + '_std'].to_numpy(), couleur, horizontal))

def tracer_ecarts(ax):
    limites_x, limites_y = ax.get_xlim(), ax.get_ylim()
    for x, y, ecarts, couleur, horizontal in getattr(ax, '_ecarts_experimentaux', []):
        valeurs = ecarts_visibles(ecarts, limites_x if horizontal else limites_y)
        valides = np.isfinite(valeurs)
        if valides.any():
            erreurs = {'xerr' if horizontal else 'yerr': valeurs[valides]}
            ax.errorbar(x[valides], y[valides], **erreurs, fmt = 'none',
                        capsize = 5, color = couleur, zorder = 6, elinewidth = 1.2)
    # Le seuil reste celui des axes sans barres. Les limites automatiques
    # peuvent s'élargir pour ne pas couper une barre d'erreur visible.
    ax.autoscale_view()

def mesures(ax, table, x, y, couleur, marque, nom):
    # Les croix signalent l'extrapolation LLT ; les prises Cp sont plus denses.
    taille = 18 if marque == 'x' else 6 if y == 'Cp' else 12 if marque == '*' else 9
    epaisseur = 2 if marque == 'x' else 1
    ax.plot(table[x], table[y], marque, color = couleur, label = nom, ms = taille, mew = epaisseur, zorder = 5)
    ajouter_ecarts(ax, table, x, y, couleur)


# 2. Comparaison commune des coefficients de force et de moment
@lru_cache(maxsize=1)
def polaire_panneaux():
    angles = np.arange(0, 20.01, 0.5)
    return angles, [solve_panel(panel_geometry(), angle) for angle in angles]

def charge(coeff, cle, titre, unite):
    angles, panneaux = polaire_panneaux()
    inv = courbe(0)
    ax = figure(titre, '2D or effective angle [deg]', unite, (10, 8))
    if cle != 'Cdp':
        mince = portance(angles) if cle == 'Cl' else moment(angles)
        champ = 'cl_cp' if cle == 'Cl' else 'cm_c4'
        ax.plot(angles, mince, 'k:', label = 'Thin airfoil theory')
        ax.plot(angles, [p[champ] for p in panneaux], 'k--', label = 'Hess-Smith')
        ax.plot(inv.Alpha, inv[cle], '-.', color = '0.5', label = 'Inviscid XFOIL')
    else:
        ax.axhline(0, ls = ':', color = 'black', label = 'Inviscid limit')
    for r, couleur in zip(REGIMES, COULEURS):
        xf = courbe(r)
        ax.plot(xf.Alpha, xf[cle], color = couleur, marker = '.', ms = 3, label = f'XFOIL {r}')
        t = coeff[coeff.regime == r]
        mesures(ax, t[t.angle < 20], 'eff', cle, couleur, 'o', f'Experiments {r}')
        mesures(ax, t[t.angle == 20], 'eff', cle, couleur, 'x', f'20 deg, LLT extrap. {r}')
    ax.set_xlim(-0.5, 20)
    sauver('06_' + cle)


# 3. Affichage des PNG déjà enregistrés
def afficher(noms):
    # L'affichage relit les PNG en résolution écran; les originaux à 300 dpi
    # restent intacts. Les fenêtres sont ouvertes sans recalcul des figures.
    with plt.rc_context({'figure.max_open_warning': 0}):
        for nom in noms:
            fig, ax = plt.subplots(figsize = (8, 6))
            with Image.open(os.path.join(DOSSIER_FIGURES, nom)) as image:
                image.thumbnail((1600, 1200))
                ax.imshow(np.asarray(image))
            ax.axis('off')
            fig.subplots_adjust(left = 0, right = 1, top = 1, bottom = 0)
            fig.canvas.manager.set_window_title(nom)
        plt.show()
