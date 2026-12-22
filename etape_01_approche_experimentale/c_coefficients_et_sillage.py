# Les pressions donnent les forces de section après correction du blocage et du vent local.
# Chaque traversée Cobra donne séparément une estimation de la traînée totale de section.
import os
import re
from pathlib import Path
import numpy as np
import pandas as pd
from outils_communs.parametres import DATA, CHORD, NU, RHO, REGIMES, ANGLES, integrer
from etape_01_approche_experimentale.a_correction_blocage import BLOCAGE
from etape_01_approche_experimentale.b_correction_3d import lift_slope, solve_llt


# 1. Intégration du contour des prises, de l'extrados à l'intrados
def forces(x, y, cp, angle):
    cp_bf = (cp[0] + cp[-1]) / 2
    x = np.r_[CHORD, x, CHORD]
    y = np.r_[0, y, 0]
    cp = np.r_[cp_bf, cp, cp_bf]
    p = (cp[1:] + cp[:-1]) / 2
    fx = -p * np.diff(y)
    fy = p * np.diff(x)
    xm = (x[1:] + x[:-1]) / 2
    ym = (y[1:] + y[:-1]) / 2
    cm = np.sum(-(xm - CHORD / 4) * fy + ym * fx) / CHORD**2
    cn = fy.sum() / CHORD
    ca = fx.sum() / CHORD
    cl, cdp = projection(cn, ca, angle)
    return cn, ca, cl, cdp, cm

def projection(cn, ca, angle):
    alpha = np.deg2rad(angle)
    return cn * np.cos(alpha) - ca * np.sin(alpha), cn * np.sin(alpha) + ca * np.cos(alpha)


# 2. Déficit de quantité de mouvement à pression statique supposée rétablie
def sillage(y, u):
    ordre = np.argsort(y)
    y, u = y[ordre], u[ordre]
    vitesse = u[np.abs(y) >= 0.03].mean()
    rapport = u / vitesse
    cd = 2 / CHORD * integrer(rapport * (1 - rapport), y)
    return y, rapport, vitesse, cd


# 3. Fichiers bruts des groupes, classés dans le même ordre que l'archive
# d'origine. Les fichiers de description et les anciennes archives sont ignorés.
def fichiers_mesures():
    fichiers = sorted(Path(DATA).glob('group_*/*.dat'), key=lambda p: p.as_posix())
    if not fichiers:
        raise FileNotFoundError(f'Aucune mesure brute dans {DATA}. Vérifier le dépôt téléchargé.')
    return fichiers


# 4. Traitement par essai avant toute moyenne
def analyser(blocage=BLOCAGE):
    rapports = {r: solve_llt(lift_slope(r))[2] for r in REGIMES}
    essais, prises, sillages, profils = [], [], [], []
    for nom in fichiers_mesures():
        fichier = os.path.basename(nom)
        with open(nom, 'rb') as flux:
            entete = flux.readline().decode()
            angle = float(re.search(r'AoA:\s*([-\d.]+)', entete)[1])
            valeurs = np.loadtxt(flux)
        if not np.isfinite(valeurs).all():
            raise ValueError(f'Mesure invalide dans {nom}')

        if fichier.endswith('_wake.dat'):
            y, rapport, u, cd = sillage(*valeurs.T)
            if angle != 0 or len(y) != 21:
                raise ValueError(f'Traversée inattendue dans {nom}')
            sillages.append([fichier, angle, u, u * CHORD / NU, cd])
            profils.extend([fichier, yi, vi] for yi, vi in zip(y, rapport))
            continue

        if angle not in ANGLES:
            continue
        vitesse = float(re.search(r'Uinf:\s*([\d.]+)', entete)[1])
        regime = REGIMES[0] if vitesse < 15 else REGIMES[1]
        u = vitesse * (1 + blocage)
        re_corr = u * CHORD / NU
        alpha_i = angle * rapports[regime]
        eff = angle - alpha_i
        x, y, pression = valeurs.T
        cp = pression / (0.5 * RHO * u**2)
        cn, ca, cl, cdp, cm = forces(x, y, cp, eff)
        cl_brut, cdp_brut = projection(cn, ca, angle)
        essais.append([fichier, regime, angle, vitesse, u, re_corr, alpha_i, eff, cn, ca, cl_brut, cdp_brut, cl, cdp, cm, cp.min()])
        for i in range(len(cp)):
            prises.append([fichier, regime, angle, i, x[i] / CHORD, y[i] / CHORD, cp[i]])

    colonnes = ['fichier', 'regime', 'angle', 'vitesse', 'u', 'Re', 'induit', 'eff', 'Cn', 'Ca', 'Cl_brut', 'Cdp_brut', 'Cl', 'Cdp', 'Cm', 'Cp_min']
    essais = pd.DataFrame(essais, columns=colonnes)
    prises = pd.DataFrame(prises, columns=['fichier', 'regime', 'angle', 'prise', 'x', 'y', 'Cp'])
    sillages = pd.DataFrame(sillages, columns=['fichier', 'angle', 'u', 'Re', 'Cd'])
    profils = pd.DataFrame(profils, columns=['fichier', 'y', 'rapport'])
    if len(essais) != 83 or len(sillages) != 12 or len(prises) != 83 * 39:
        raise ValueError('Vérifier les 83 essais, les 39 prises et les 12 traversées.')
    if prises.groupby('prise')[['x', 'y']].nunique().max().max() != 1 or profils.y.nunique() != 21:
        raise ValueError('Les positions des prises ou de la sonde diffèrent entre essais.')
    return essais, prises, sillages, profils
