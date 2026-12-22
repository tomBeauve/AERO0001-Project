# Vérifie la convergence de Hess-Smith puis compare les Cp non visqueux.
import argparse
from outils_communs.parametres import PANNEAUX
from etape_02_approche_theorique_numerique.b_hess_smith import build_panel_geometry, solve_panel, panel_geometry
from etape_02_approche_theorique_numerique.c_xfoil import read_cp, executable, serie, configurer
from outils_communs.style_graphiques import figure, sauver, afficher


# 1. Deux calculs indépendants de portance à 5 deg
def convergence():
    nombres = [40, 80, 160, 320, 640]
    cp, kj = [], []
    for n in nombres:
        geometrie = panel_geometry() if n == PANNEAUX else build_panel_geometry(n)
        resultat = solve_panel(geometrie, 5)
        cp.append(resultat['cl_cp'])
        kj.append(resultat['cl_kj'])
        print(f"{n} panneaux, Cl pression = {cp[-1]:.6f}, Cl circulation = {kj[-1]:.6f}, Cd résiduel = {resultat['cd_cp']:.6g}")
    return nombres, cp, kj


# 2. Graphiques de validation
def graphes(controle):
    ax = figure('Hess-Smith convergence at 5 deg', 'Number of panels', r'$C_l$ [-]')
    n, cp_portance, kj = controle
    ax.plot(n, cp_portance, 'o-', label = 'Pressure integration')
    ax.plot(n, kj, 's--', label = 'Kutta-Joukowski')
    ax.axvline(PANNEAUX, color = 'grey', ls = ':', label = 'Selected mesh')
    sauver('03_convergence')

    angle_xf, xf = read_cp(0, 7.5)
    ax = figure(f'Inviscid comparison at {angle_xf:g} deg', 'x/c [-]', r'$C_p$ [-]')
    p = solve_panel(panel_geometry(), angle_xf)
    ax.plot(p['x_c'], p['cp'], '-', color = '#006ea6', linewidth = 4, label = 'Hess-Smith', zorder = 3)
    ax.plot(xf.x, xf.Cp, color = '#d62728', linestyle = (0, (5, 3)), linewidth = 3.5, label = 'XFOIL', zorder = 4)
    ax.invert_yaxis()
    sauver('04_validation_cp')


# 3. Lancement indépendant
def main():
    parser = argparse.ArgumentParser(description='Convergence Hess-Smith et validation non visqueuse')
    parser.add_argument('--exe')
    parser.add_argument('--force', action='store_true')
    parser.add_argument('--no-show', action='store_true')
    args = parser.parse_args()
    dossier, _ = serie(executable(args.exe), 0, force=args.force)
    configurer({0: dossier})
    graphes(convergence())
    if not args.no_show:
        afficher(['03_convergence.png', '04_validation_cp.png'])

if __name__ == '__main__':
    main()
