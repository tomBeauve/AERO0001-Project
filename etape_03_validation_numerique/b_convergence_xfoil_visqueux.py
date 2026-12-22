# Étude de convergence propre à XFOIL visqueux : maillage, tolérances sur
# les coefficients et couverture selon le plafond d'itérations. Les séries
# générées sont mises en cache et les graphiques peuvent être relus directement.
import argparse
import os
import numpy as np
import pandas as pd
from outils_communs import cache
from etape_02_approche_theorique_numerique.c_xfoil import executable, identite, serie, tentative
from etape_02_approche_theorique_numerique.c_xfoil import grille, commandes
from outils_communs.parametres import DOSSIER, CALCULS_XFOIL, REGIMES, PANNEAUX_XFOIL, ITER_XFOIL, ITER_RELANCE, VACC
from outils_communs.style_graphiques import afficher
from etape_03_validation_numerique.e_figures_convergence import graphes_xfoil as graphes


# 1. Configurations de l'étude et noms des sorties
NOMBRES = (100, 160, 240, 320, 340, 350, 360)
REFERENCE = 360
ITERATIONS = (ITER_XFOIL, ITER_RELANCE)
ALPHA_TEST = 15.0
SEUIL_MAILLAGE = 1.0 # En pourcentage, distinct du seuil statistique expérimental
GRANDEURS = ['Cl', 'Cd', 'Cdp']
ETAPES = [str(ITER_XFOIL), str(ITER_RELANCE), 'Relances']
NOMS = [f'11_xfoil_convergence_{r}.png' for r in REGIMES] + ['12_xfoil_iterations.png']
TABLES = ['xfoil_convergence_maillage.csv', 'xfoil_convergence_iterations.csv']


# 2. Lecture stricte d'une tentative déjà enregistrée
# Même clé que tentative() dans c_xfoil.py. En mode graphes, aucun appel
# à tentative() n'est effectué : cette fonction pourrait lancer XFOIL.
def lire_tentative(exe, re, it):
    texte = commandes(re, PANNEAUX_XFOIL, it, vacc=VACC, profils=True)
    signature = cache.cle({'identite': identite(exe), 'commandes': texte})
    dossier = os.path.join(CALCULS_XFOIL, 'tentatives', signature)
    manifeste = cache.lire(dossier, 'cache.json', signature)
    if not manifeste or 'polaire.csv' not in manifeste['fichiers']:
        raise RuntimeError(f'Tentative XFOIL absente ou périmée : Re={re}, N={PANNEAUX_XFOIL}, ITER={it}.')
    return pd.read_csv(os.path.join(dossier, 'polaire.csv'))


# 3. Comparaison des maillages et du nombre de points acceptés
def calculs(exe, force=False, actifs=None, lecture_seule=False):
    comparaisons, iterations = [], []
    for regime in REGIMES:
        re = int(float(regime))
        tables = {}
        for n in NOMBRES:
            if actifs is not None and n == PANNEAUX_XFOIL:
                table = pd.read_csv(os.path.join(actifs[re], 'polaire.csv'))
            else:
                _, table = serie(exe, re, n, profils=(n == PANNEAUX_XFOIL), force=force, lecture_seule=lecture_seule)
            tables[n] = table
        ref = tables[REFERENCE].loc[tables[REFERENCE].Alpha == ALPHA_TEST, GRANDEURS]
        for n, table in tables.items():
            point = table.loc[table.Alpha == ALPHA_TEST, GRANDEURS]
            valeurs = [point[c].item() if len(point) else np.nan for c in GRANDEURS]
            # L'écart reste indéfini si la référence est absente ou nulle.
            ecarts = [100 * abs(v - ref[c].item()) / abs(ref[c].item()) if len(ref) and ref[c].item() != 0 else np.nan for c, v in zip(GRANDEURS, valeurs)]
            comparaisons.append([re, n, ALPHA_TEST, *valeurs, *ecarts])
        for it in ITERATIONS:
            # Deux balayages du même maillage : 250 puis 500, à VACC normal.
            if lecture_seule:
                table = lire_tentative(exe, re, it)
            else:
                _, table = tentative(exe, re, PANNEAUX_XFOIL, it, vacc=VACC, profils=True,
                                    force=force and it != ITER_XFOIL)
            iterations.append([re, str(it), len(table), len(grille())])
        # La dernière barre compte la série retenue après les relances ciblées
        # à 500 et VACC=0 si nécessaire, pas un nouveau balayage complet.
        iterations.append([re, 'Relances', len(tables[PANNEAUX_XFOIL]), len(grille())])
    maillage = pd.DataFrame(comparaisons, columns=['Re', 'N', 'Alpha', *GRANDEURS, *[c + '_erreur_pct' for c in GRANDEURS]])
    iteration = pd.DataFrame(iterations, columns=['Re', 'maximum', 'converges', 'attendus'])
    return maillage, iteration


# 4. Cache de l'étude numérique
def etudier(exe, force=False, actifs=None, lecture_seule=False):
    dossier = os.path.join(DOSSIER, 'resultats')
    signature = cache.cle({'identite': identite(exe), 'maillages': NOMBRES, 'iterations': ITERATIONS,
                           'regimes': REGIMES, 'grille': grille().tolist(), 'alpha_test': ALPHA_TEST,
                           'sources': cache.sources_calcul(DOSSIER, ['etape_03_validation_numerique/b_convergence_xfoil_visqueux.py', 'outils_communs/parametres.py', 'etape_02_approche_theorique_numerique/c_xfoil.py', 'outils_communs/cache.py'], 'convergence_xfoil')})
    if not force and cache.lire(dossier, 'cache_convergence.json', signature):
        tables = tuple(pd.read_csv(os.path.join(dossier, nom), dtype={'maximum': str}) for nom in TABLES)
        print('Étude de convergence XFOIL en cache.')
    else:
        # Une mise à jour des graphes peut laisser un ancien cache de synthèse.
        # Reconstruire les deux CSV à partir des séries et tentatives vérifiées,
        # sans autoriser de nouvelle simulation en mode lecture seule.
        tables = calculs(exe, force, actifs, lecture_seule=lecture_seule)
        if lecture_seule:
            print('Tableaux de convergence XFOIL reconstruits à partir du cache, sans simulation.')
        os.makedirs(dossier, exist_ok=True)
        for nom, table in zip(TABLES, tables):
            table.to_csv(os.path.join(dossier, nom), index=False)
        cache.enregistrer(dossier, 'cache_convergence.json', signature, TABLES)
    return tables

def main():
    parser = argparse.ArgumentParser(description='Étude de convergence XFOIL visqueux')
    parser.add_argument('--exe')
    parser.add_argument('--force', action='store_true')
    parser.add_argument('--no-show', action='store_true')
    args = parser.parse_args()
    tables = etudier(executable(args.exe), args.force)
    graphes(*tables)
    if not args.no_show:
        afficher(NOMS)

if __name__ == '__main__':
    main()
