# Lance les simulations, traite les mesures, valide les méthodes et appelle
# graphes.py pour produire les figures. Les caches valides sont réutilisés.
import argparse
from etape_02_approche_theorique_numerique.c_xfoil import executable, preparer
from etape_02_approche_theorique_numerique.e_relances_xfoil import completer
from etape_01_approche_experimentale.a_correction_blocage import VOLUME, BLOCAGE
from etape_01_approche_experimentale.d_statistiques import experimentales
from etape_01_approche_experimentale.c_coefficients_et_sillage import fichiers_mesures
from etape_03_validation_numerique.b_convergence_xfoil_visqueux import etudier as etudier_xfoil
from etape_03_validation_numerique.c_convergence_llt import etudier as etudier_llt
from outils_communs.style_graphiques import afficher
import graphes


# 1. Lancement complet
def main():
    parser = argparse.ArgumentParser(description='Projet NACA 0018 autonome')
    parser.add_argument('--exe', help='Chemin vers XFOIL (facultatif sous Windows)')
    parser.add_argument('--force', action='store_true', help='Recalculer tous les résultats')
    parser.add_argument('--no-show', action='store_true', help='Enregistrer les graphes sans fenêtres')
    args = parser.parse_args()
    try:
        fichiers_mesures()
    except FileNotFoundError as erreur:
        parser.error(str(erreur))
    # XFOIL doit précéder les corrections expérimentales car la LLT utilise la
    # pente de portance 2D calculée par le solveur pour chaque Reynolds.
    exe = executable(args.exe)
    actifs = preparer(exe, args.force)
    completer(exe, actifs)
    resultats = experimentales(actifs, args.force)
    coefficients, _, cobra, _ = resultats
    print(f'Volume = {VOLUME:.6f} m3, blocage = {100 * BLOCAGE:.4f} %')
    print(coefficients[['regime', 'angle', 'eff', 'n', 'Cl', 'Cl_std', 'Cdp', 'Cm']].round(5).to_string(index=False))
    print(f'Cobra, Cd moyen = {cobra.Cd.item():.6f}, écart-type = {cobra.Cd_std.item():.7f}')
    tables_xfoil = etudier_xfoil(exe, args.force, actifs)
    table_llt = etudier_llt(args.force)
    graphes.generer(actifs, resultats, tables_xfoil, table_llt, args.force)
    print('Résultats : resultats/ ; graphiques : graphes/.')
    if not args.no_show:
        afficher(graphes.noms_figures())

if __name__ == '__main__':
    main()
