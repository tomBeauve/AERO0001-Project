# Les répétitions comparables donnent une moyenne et un écart-type d'échantillon.
# Une mesure isolée conserve sa valeur et son écart-type reste indéfini.
import os
import numpy as np
import pandas as pd
from outils_communs.parametres import DOSSIER, DATA, SEUIL
from outils_communs import cache
from etape_01_approche_experimentale.c_coefficients_et_sillage import analyser, fichiers_mesures


# 1. Calcul des statistiques par condition et position
def resumer(table, groupes, grandeurs):
    mesures = table.groupby(groupes)
    resultat = mesures[grandeurs].mean()
    resultat['n'] = mesures.size()
    for nom in grandeurs:
        resultat[nom + '_std'] = mesures[nom].std(ddof=1)
    return resultat.reset_index()

def traiter(tables):
    essais, prises, sillages, profils = tables
    coefficients = resumer(essais, ['regime', 'angle'], list(essais.columns[3:]))
    cp = resumer(prises, ['regime', 'angle', 'prise', 'x', 'y'], ['Cp'])
    cobra = resumer(sillages, ['angle'], ['u', 'Re', 'Cd'])
    profil = resumer(profils, ['y'], ['rapport'])
    return coefficients, cp, cobra, profil


# 2. Affichage uniquement, sans altérer les écarts-types enregistrés
def barres(table, nom):
    moyenne = table[nom].to_numpy()
    ecart = table[nom + '_std'].to_numpy()
    visible = np.isfinite(ecart) & (ecart > 0) & (ecart >= SEUIL * np.abs(moyenne))
    return np.where(visible, ecart, np.nan)


# 3. Un fichier par type de résultat, sans dupliquer les entrées de mesure
def enregistrer(resultats, individuels):
    dossier = os.path.join(DOSSIER, 'resultats')
    os.makedirs(dossier, exist_ok=True)
    noms = ['coefficients', 'pressions', 'cobra', 'profil_cobra', 'essais', 'traversees']
    for nom, table in zip(noms, (*resultats, individuels[0], individuels[2])):
        table.to_csv(os.path.join(dossier, nom + '.csv'), index=False, float_format='%.12g')


def lire_resultats():
    dossier = os.path.join(DOSSIER, 'resultats')
    return tuple(pd.read_csv(os.path.join(dossier, nom + '.csv'), dtype={'regime': str})
                 for nom in ('coefficients', 'pressions', 'cobra', 'profil_cobra'))


# 4. Préparation et lecture des résultats expérimentaux
def experimentales(actifs, force=False, lecture_seule=False):
    dossier = os.path.join(DOSSIER, 'resultats')
    mesures = {f.relative_to(DATA).as_posix(): cache.empreinte(f) for f in fichiers_mesures()}
    signature = cache.cle({'mesures': mesures,
                           'polaires': {re: cache.empreinte(os.path.join(actifs[re], 'polaire.csv')) for re in (216000, 677000)},
                           'sources': cache.sources(DOSSIER, ['outils_communs/parametres.py', 'etape_01_approche_experimentale/a_correction_blocage.py', 'etape_01_approche_experimentale/c_coefficients_et_sillage.py', 'etape_01_approche_experimentale/b_correction_3d.py', 'etape_01_approche_experimentale/d_statistiques.py', 'etape_02_approche_theorique_numerique/c_xfoil.py', 'outils_communs/cache.py'])})
    noms = [nom + '.csv' for nom in ('coefficients', 'pressions', 'cobra', 'profil_cobra', 'essais', 'traversees')]
    if not force and cache.lire(dossier, 'cache_experimental.json', signature):
        print('Mesures corrigées et statistiques en cache.')
        return lire_resultats()
    if lecture_seule:
        raise RuntimeError('Résultats expérimentaux absents ou périmés. Lancer main.py.')
    individuels = analyser()
    resultats = traiter(individuels)
    enregistrer(resultats, individuels)
    cache.enregistrer(dossier, 'cache_experimental.json', signature, noms)
    return lire_resultats()
