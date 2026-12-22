# Étude de convergence de la correction 3D par la ligne portante (LLT).
# On compare l'incidence induite à la position des prises de pression pour
# différents nombres de modes impairs, aux deux Reynolds expérimentaux.
# Le résultat à 60 modes sert de référence numérique; les données et le
# graphique sont conservés dans le cache local du projet.
import argparse
import os
import numpy as np
import pandas as pd
from outils_communs import cache
from outils_communs.parametres import DOSSIER, REGIMES
from etape_01_approche_experimentale.b_correction_3d import lift_slope, solve_llt
from etape_02_approche_theorique_numerique.c_xfoil import executable, preparer
from etape_02_approche_theorique_numerique.c_xfoil import dossier_serie
from outils_communs.style_graphiques import afficher
from etape_03_validation_numerique.e_figures_convergence import graphe_llt as graphe


# 1. Configurations de l'étude
NOMBRES = (5, 10, 20, 30, 40, 60)
REFERENCE = 60
ALPHA_TEST = 10.0
SEUIL_LLT = 0.001 # Erreur relative en pourcentage
NOM_TABLE = 'llt_convergence.csv'
NOM_FIGURE = '13_llt_convergence.png'


# 2. Calcul de l'incidence induite locale et de son erreur relative
def calculer():
    lignes = []
    for regime in REGIMES:
        pente = lift_slope(regime)
        # solve_llt renvoie le rapport entre les deux incidences (sans unité).
        angles = {n: ALPHA_TEST * solve_llt(pente, n)[2] for n in NOMBRES}
        reference = angles[REFERENCE]
        if not np.isfinite(reference) or reference == 0:
            raise ValueError(f'Incidence induite de référence invalide à Re = {regime}')
        for n, angle in angles.items():
            erreur = 100 * abs(angle - reference) / abs(reference)
            lignes.append([int(float(regime)), n, pente, ALPHA_TEST, angle, reference, erreur])
    return pd.DataFrame(lignes, columns=['Re', 'N_modes', 'a0_rad', 'Alpha_deg',
                                        'Alpha_i_deg', 'Alpha_i_ref_deg', 'erreur_pct'])


# 3. Cache du tableau
def etudier(force=False, lecture_seule=False):
    dossier = os.path.join(DOSSIER, 'resultats')
    signature = cache.cle({'polaires': {r: cache.empreinte(os.path.join(dossier_serie(r), 'polaire.csv')) for r in REGIMES},
                           'sources': cache.sources_calcul(DOSSIER, ['etape_03_validation_numerique/c_convergence_llt.py', 'etape_01_approche_experimentale/b_correction_3d.py', 'etape_02_approche_theorique_numerique/c_xfoil.py', 'outils_communs/parametres.py', 'outils_communs/cache.py'], 'convergence_llt'),
                           'modes': NOMBRES, 'reference': REFERENCE, 'alpha': ALPHA_TEST})
    if not force and cache.lire(dossier, 'cache_llt.json', signature):
        table = pd.read_csv(os.path.join(dossier, NOM_TABLE))
        print('Étude de convergence LLT en cache.')
    else:
        # La LLT ne lance pas XFOIL : elle utilise les polaires préparées
        # et vérifiées en amont. Son tableau peut donc être reconstruit ici.
        table = calculer()
        if lecture_seule:
            print('Tableau de convergence LLT reconstruit à partir des polaires en cache.')
        os.makedirs(dossier, exist_ok=True)
        table.to_csv(os.path.join(dossier, NOM_TABLE), index=False)
        cache.enregistrer(dossier, 'cache_llt.json', signature, [NOM_TABLE])
        print(table[['Re', 'N_modes', 'Alpha_i_deg', 'erreur_pct']].to_string(index=False))
    return table


# 4. Exécution indépendante (sans mesures de soufflerie)
def main():
    parser = argparse.ArgumentParser(description='Convergence des modes impairs de la LLT')
    parser.add_argument('--exe', help='Chemin vers XFOIL (facultatif sous Windows)')
    parser.add_argument('--force', action='store_true', help='Recalculer l’étude LLT')
    parser.add_argument('--no-show', action='store_true', help='Enregistrer la figure sans fenêtre')
    args = parser.parse_args()
    # La pente 2D provient des polaires XFOIL du projet, réutilisées si elles
    # existent. --force recalcule ici la LLT, pas des polaires déjà valides.
    preparer(executable(args.exe))
    table = etudier(args.force)
    graphe(table)
    if not args.no_show:
        afficher([NOM_FIGURE])

if __name__ == '__main__':
    main()
