# Complète une polaire visqueuse déjà calculée lorsque des incidences manquent.
# On tente la convergence en revenant depuis l'incidence supérieure, au même
# pas de 0,5 degré, avec 500 itérations et VACC = 0. Les tentatives déjà
# calculées sont réutilisées et les résultats convergés existants sont conservés.
# Aucun fichier de résultat d'un autre groupe ni point interpolé n'est utilisé.
import os
import shutil
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from outils_communs import cache
from outils_communs.parametres import DOSSIER, REYNOLDS_XFOIL, PANNEAUX_XFOIL, ITER_RELANCE, PAS_XFOIL
from etape_02_approche_theorique_numerique.c_xfoil import grille, tentative


# 1. Intégration de nouvelles incidences dans une série vérifiée
def completer_serie(exe, reynolds, dossier):
    dossier = Path(dossier)
    manifeste = cache.lire(dossier, 'cache.json', dossier.name)
    if not manifeste:
        raise RuntimeError(f'Série XFOIL invalide : {dossier}')
    table = pd.read_csv(dossier / 'polaire.csv')
    acquis = set(table.Alpha)
    ajouts = []
    profils = {}
    for angle in sorted(set(grille()) - acquis, reverse=True):
        voisin = angle + PAS_XFOIL
        if voisin not in acquis:
            continue
        # La direction décroissante donne une autre initialisation de la
        # couche limite. Le cache de tentative inclut les commandes exactes.
        source, nouveaux = tentative(exe, reynolds, PANNEAUX_XFOIL, ITER_RELANCE,
                                      angles=(voisin, angle), vacc=0.0, profils=True)
        source = Path(source)
        ligne = nouveaux[nouveaux.Alpha == angle]
        nom = f'cp_{angle:04.1f}.csv'
        if len(ligne) != 1 or not (source / nom).is_file():
            print(f'Re={reynolds}, alpha={angle:g} deg : relance décroissante non retenue.')
            continue
        ajouts.append(ligne.assign(iterations_max=ITER_RELANCE, vacc=0.0, tentative=source.name))
        profils[nom] = source / nom
        acquis.add(angle)
    if not ajouts:
        return 0

    complete = pd.concat([table, *ajouts], ignore_index=True).sort_values('Alpha')
    diagnostic = pd.DataFrame({'Alpha': grille()}).merge(complete, on='Alpha', how='left')
    diagnostic['etat'] = np.where(diagnostic.Cl.isna(), 'absent', 'converge')
    douteux = ((diagnostic.Cd <= 0) | (diagnostic.Cdp > diagnostic.Cd) |
               ~diagnostic.Top_Xtr.between(0, 1) | ~diagnostic.Bot_Xtr.between(0, 1)) & diagnostic.Cl.notna()
    diagnostic.loc[douteux, 'etat'] = 'coherence_a_verifier'
    informations = dict(manifeste['informations'], absents=sorted(set(grille()) - acquis))

    # Préparer l'ensemble des sorties avant de remplacer la série. Restaurer
    # l'ancienne version si le remplacement échoue (notamment sous Windows).
    with tempfile.TemporaryDirectory(dir=dossier.parent, prefix='relance_') as temporaire:
        travail = Path(temporaire) / 'nouvelle'
        travail.mkdir()
        for nom in manifeste['fichiers']:
            shutil.copy2(dossier / nom, travail / nom)
        complete.to_csv(travail / 'polaire.csv', index=False)
        diagnostic.to_csv(travail / 'diagnostic.csv', index=False)
        for nom, source in profils.items():
            shutil.copy2(source, travail / nom)
        cache.enregistrer(travail, 'cache.json', dossier.name, os.listdir(travail), informations)
        sauvegarde = Path(temporaire) / 'ancienne'
        os.replace(dossier, sauvegarde)
        try:
            os.replace(travail, dossier)
        except OSError:
            os.replace(sauvegarde, dossier)
            raise

    print(f'Re={reynolds} : {len(complete)}/{len(grille())} points après relance décroissante.')
    return len(ajouts)


# 2. Complément des deux séries principales avant les analyses du projet
def completer(exe, actifs):
    for reynolds in REYNOLDS_XFOIL:
        if completer_serie(exe, reynolds, actifs[reynolds]):
            # La couverture après relances a changé : reconstruire le tableau
            # de convergence avec les séries et tentatives déjà enregistrées.
            (Path(DOSSIER) / 'resultats' / 'cache_convergence.json').unlink(missing_ok=True)
