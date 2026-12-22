# Génère les figures dans graphes/ dans l'ordre de la démarche.
# En exécution indépendante, seules les entrées numériques valides en cache
# sont lues : aucune simulation XFOIL ni correction expérimentale n'est lancée.
# Si nécessaire, les tableaux de convergence sont reconstruits à partir du cache.
import argparse
import os
from outils_communs import cache
from outils_communs.parametres import DOSSIER, REGIMES, ANGLES
from outils_communs.style_graphiques import DOSSIER_FIGURES, afficher
from etape_02_approche_theorique_numerique.c_xfoil import executable, preparer
from etape_01_approche_experimentale.d_statistiques import experimentales
from etape_01_approche_experimentale.e_figures_experimentales import dispositif
from etape_03_validation_numerique import a_convergence_hess_smith as hess_smith
from etape_03_validation_numerique import b_convergence_xfoil_visqueux as xfoil
from etape_03_validation_numerique import c_convergence_llt as llt
from etape_03_validation_numerique.d_controles_physiques import verifier
from etape_04_comparaisons_aerodynamiques import a_pression_et_moment as pression_moment
from etape_04_comparaisons_aerodynamiques import b_portance_et_decrochage as portance
from etape_04_comparaisons_aerodynamiques import c_couche_limite_et_transition as couche_limite
from etape_04_comparaisons_aerodynamiques import d_trainee_et_sillage as trainee
from etape_04_comparaisons_aerodynamiques import e_reynolds_et_finesse as performances


# 1. Inventaire dans l'ordre de la démarche scientifique
def noms_figures():
    noms = ['01_profil.png', '02_incidence.png', '03_convergence.png', '04_validation_cp.png', *xfoil.NOMS, llt.NOM_FIGURE]
    noms += [f'05_cp_{r}_{angle:02d}.png' for r in REGIMES for angle in ANGLES]
    noms += ['06_Cm.png', '06_Cl.png', '07_upper.png', '07_lower.png', '07_frottement.png',
             '06_Cdp.png', '08_sillage.png', '08_trainee.png', '09_finesse.png', '09_polaire.png']
    return noms


# 2. Génération et sauvegarde des figures à partir des entrées numériques
def generer(actifs, resultats, tables_xfoil, table_llt, force=False):
    dossier = os.path.join(DOSSIER, 'resultats')
    tables = ['coefficients.csv', 'pressions.csv', 'cobra.csv', 'profil_cobra.csv', *xfoil.TABLES, llt.NOM_TABLE]
    sources = ['graphes.py']
    for partie in ('etape_01_approche_experimentale', 'etape_02_approche_theorique_numerique', 'etape_03_validation_numerique', 'etape_04_comparaisons_aerodynamiques', 'outils_communs'):
        sources.extend(partie + '/' + nom for nom in sorted(os.listdir(os.path.join(DOSSIER, partie))) if nom.endswith('.py') and nom != 'tests.py')
    signature = cache.cle({'tables': cache.sources(dossier, tables),
                           'simulations': {re: cache.empreinte(os.path.join(chemin, 'cache.json')) for re, chemin in actifs.items()},
                           'sources': cache.sources(DOSSIER, sources)})
    if not force and cache.lire(DOSSIER_FIGURES, 'cache_figures.json', signature):
        print(f'Les {len(noms_figures())} figures sont en cache.')
        return
    coefficients, cp, cobra, profil = resultats
    dispositif(coefficients, cp)
    verifier(coefficients)
    hess_smith.graphes(hess_smith.convergence())
    xfoil.graphes(*tables_xfoil)
    llt.graphe(table_llt)
    pression_moment.pressions(coefficients, cp)
    pression_moment.moment(coefficients)
    portance.portance(coefficients)
    couche_limite.couche()
    trainee.pression(coefficients)
    trainee.trainee(cobra, profil)
    performances.performances()
    cache.enregistrer(DOSSIER_FIGURES, 'cache_figures.json', signature, noms_figures())


# 3. Lancement indépendant, sans lancer les calculs expérimentaux ou XFOIL
def main():
    parser = argparse.ArgumentParser(description='Génération et affichage des graphes à partir des résultats disponibles')
    parser.add_argument('--exe', help='Chemin vers XFOIL utilisé pour vérifier le cache')
    parser.add_argument('--force', action='store_true', help='Régénérer uniquement les images')
    parser.add_argument('--no-show', action='store_true', help='Ne pas ouvrir les fenêtres')
    args = parser.parse_args()
    try:
        exe = executable(args.exe)
        actifs = preparer(exe, lecture_seule=True)
        resultats = experimentales(actifs, lecture_seule=True)
        tables_xfoil = xfoil.etudier(exe, actifs=actifs, lecture_seule=True)
        table_llt = llt.etudier(lecture_seule=True)
    except (OSError, RuntimeError) as erreur:
        parser.error(f'{erreur} Si un calcul manque réellement, lancer main.py --no-show (sans --force).')
    generer(actifs, resultats, tables_xfoil, table_llt, args.force)
    print(f'Les {len(noms_figures())} PNG sont disponibles dans graphes/.')
    if not args.no_show:
        afficher(noms_figures())

if __name__ == '__main__':
    main()
