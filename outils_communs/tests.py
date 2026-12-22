# Vérifications physiques élémentaires, de la structure XFOIL et des caches.
# Avec --integration, les mesures originales et nos propres simulations sont
# également contrôlées. Aucun résultat calculé par un autre groupe n'est requis.
import argparse
import os
import tempfile
import numpy as np
import pandas as pd
from outils_communs import cache
from outils_communs.parametres import CHORD, REGIMES, REYNOLDS_XFOIL, PANNEAUX_XFOIL, NCRIT
from etape_01_approche_experimentale.c_coefficients_et_sillage import sillage, fichiers_mesures
from etape_01_approche_experimentale.d_statistiques import resumer
from etape_02_approche_theorique_numerique.c_xfoil import grille, lire_brut, lire_cp_brut, read_polar, read_cp, read_bl, manquants
from etape_02_approche_theorique_numerique.b_hess_smith import panel_geometry, solve_panel
from etape_01_approche_experimentale.b_correction_3d import lift_slope, solve_llt
from etape_02_approche_theorique_numerique.c_xfoil import commandes, geometrie, executable, preparer


# 1. Contrôles indépendants de XFOIL et du laboratoire
def verifier():
    from etape_03_validation_numerique.b_convergence_xfoil_visqueux import ITERATIONS, NOMS, TABLES, GRANDEURS
    assert REYNOLDS_XFOIL == (216000, 677000)
    assert ITERATIONS == (250, 500) and len(NOMS) == 3 and len(TABLES) == 2
    assert GRANDEURS == ['Cl', 'Cd', 'Cdp']
    from etape_03_validation_numerique.c_convergence_llt import NOMBRES, REFERENCE, SEUIL_LLT, NOM_FIGURE
    from graphes import noms_figures
    figures = noms_figures()
    assert len(figures) == len(set(figures)) == 30
    assert all(f'11_xfoil_convergence_{r}.png' in figures for r in REGIMES)
    assert '11_xfoil_convergence.png' not in figures
    assert sum(nom.startswith('05_cp_') for nom in figures) == 12
    assert '02_incidence.png' in figures and '10_reynolds.png' not in figures
    assert NOMBRES == (5, 10, 20, 30, 40, 60) and REFERENCE == 60 and SEUIL_LLT == 0.001
    assert len(grille()) == 41 and grille()[0] == 0 and grille()[-1] == 20
    assert sillage(np.linspace(-0.05, 0.05, 21), np.ones(21))[3] == 0
    assert abs(solve_panel(panel_geometry(), 0)['cl_cp']) < 1e-10
    contour = np.loadtxt(geometrie().splitlines()[1:])
    assert contour.shape == (401, 2)
    np.testing.assert_array_equal(contour[[0, -1]], [[1, 0], [1, 0]])
    np.testing.assert_allclose(contour[:201, 1], -contour[200:, 1][::-1], atol=1e-12)
    sequence = commandes(216000, PANNEAUX_XFOIL, 250).splitlines()
    assert f'N {NCRIT}' in sequence and f'N {PANNEAUX_XFOIL}' in sequence
    assert len([l for l in sequence if l.startswith('ALFA ')]) == 41
    assert 'ALFA 20.0' in sequence and 'VPAR' not in commandes(0, 320, 250)
    t = pd.DataFrame({'angle': [0, 0, 5], 'Cl': [0.99, 1.01, 0.2]})
    stats = resumer(t, ['angle'], ['Cl'])
    assert stats.n.tolist() == [2, 1] and np.isnan(stats.Cl_std.iloc[1])
    from outils_communs.style_graphiques import ecarts_visibles
    np.testing.assert_allclose(ecarts_visibles([0.001, 0.01, 0.02, 0.04, 0.08, np.nan, 0], (2, 0)),
                               [np.nan, np.nan, np.nan, 0.04, 0.08, np.nan, np.nan], equal_nan=True)
    assert np.isnan(ecarts_visibles(stats.Cl_std, (0, 2))[0])
    assert np.isfinite(ecarts_visibles(stats.Cl_std, (0, 0.5))[0])


# 2. Contrôle des barres d'erreur et des limites des axes
def verifier_ecarts_graphiques():
    import matplotlib.pyplot as plt
    from outils_communs.style_graphiques import ajouter_ecarts, tracer_ecarts
    t = pd.DataFrame({'x': [0., 1.], 'y': [0., 1.], 'x_std': [2., np.nan], 'y_std': [2., np.nan]})
    fig, axes = plt.subplots(1, 2)
    try:
        # Axe Cp inversé : conserver l'orientation et afficher toute la barre.
        ax = axes[0]
        ax.plot(t.x, t.y, 'o')
        ax.invert_yaxis()
        ajouter_ecarts(ax, t, 'x', 'y', 'blue')
        tracer_ecarts(ax)
        assert ax.yaxis_inverted()
        assert min(ax.get_ylim()) <= -2 and max(ax.get_ylim()) >= 2
        # Sillage : écart horizontal, et limites verticales imposées conservées.
        ax = axes[1]
        ax.plot(t.x, t.y, 'o')
        ax.set_ylim(-0.5, 1.5)
        ajouter_ecarts(ax, t, 'x', 'y', 'blue', horizontal = True)
        tracer_ecarts(ax)
        assert min(ax.get_xlim()) <= -2 and max(ax.get_xlim()) >= 2
        assert ax.get_ylim() == (-0.5, 1.5)
    finally:
        plt.close(fig)


# 3. Contrôle du cache et lecture d'une polaire partielle
def verifier_cache():
    with tempfile.TemporaryDirectory() as dossier:
        fichier = os.path.join(dossier, 'polaire.txt')
        with open(fichier, 'w', encoding='utf-8') as flux:
            flux.write('alpha CL CD CDp CM Top_Xtr Bot_Xtr\n------ ---- ---- ---- ---- ---- ----\n0 0 0.01 0 0 1 1\n')
        table = lire_brut(fichier)
        assert len(table) == 1 and len(manquants(table)) == 40
        cache.enregistrer(dossier, 'cache.json', 'signature-a', ['polaire.txt'])
        assert cache.lire(dossier, 'cache.json', 'signature-a')
        assert cache.lire(dossier, 'cache.json', 'signature-b') is None
        with open(fichier, 'w', encoding='utf-8') as flux:
            flux.write('alpha CL CD CDp CM Top_Xtr Bot_Xtr\n------ ---- ---- ---- ---- ---- ----\n')
        assert lire_brut(fichier).empty
        assert cache.lire(dossier, 'cache.json', 'signature-a') is None


# 4. Lecture de CPWR : formats Linux et Windows, sans perte de points.
def verifier_cp():
    maillage = np.array([[1., 0.], [0.5, 0.1], [0., 0.], [1., 0.]])
    valeurs = [0.3, -0.5, 1., 0.3]
    with tempfile.TemporaryDirectory() as dossier:
        fichier = os.path.join(dossier, 'cp.dat')
        linux = '#      x          Cp\n' + '\n'.join(f'{x:11.5f}{cp:11.5f}' for (x, y), cp in zip(maillage, valeurs))
        windows = ('NACA 0018 PS5 bord de fuite ferme\r\n'
                   ' Alfa =   0.00000 Re =   216000.000 Xflap,Yflap =     0.000000    0.000000\r\n'
                   '#    x        y        Cp  \r\n' + '\r\n'.join(f' {x:9.5f}{y:9.5f}{cp:9.5f}' for (x, y), cp in zip(maillage, valeurs)) + '\r\n\x1a')
        for contenu in (linux, linux.split('\n', 1)[1], windows):
            with open(fichier, 'wb') as flux:
                flux.write(contenu.encode('ascii'))
            resultat = lire_cp_brut(fichier, len(maillage), maillage)
            np.testing.assert_allclose(resultat.x, maillage[:, 0])
            np.testing.assert_allclose(resultat.Cp, valeurs)
        for contenu in (linux.rsplit('\n', 1)[0], linux.replace('0.50000', '0.40000'), linux.replace('-0.50000', '      nan')):
            with open(fichier, 'wb') as flux:
                flux.write(contenu.encode('ascii'))
            try:
                lire_cp_brut(fichier, len(maillage), maillage)
            except ValueError:
                pass
            else:
                raise AssertionError('Distribution Cp incorrecte acceptée')


# 5. Reconstruction de la convergence à partir du cache, sans solveur.
def verifier_convergence_cache():
    from unittest.mock import patch
    from etape_03_validation_numerique import b_convergence_xfoil_visqueux as vx
    polaire = pd.DataFrame({'Alpha': [vx.ALPHA_TEST], 'Cl': [1.0], 'Cd': [0.03], 'Cdp': [0.02]})
    identite_test = {'exe': 'test', 'geometrie': 'test', 'sources': {}}
    with tempfile.TemporaryDirectory() as dossier:
        fichiers = []
        for re in REYNOLDS_XFOIL:
            for it in vx.ITERATIONS:
                texte = commandes(re, PANNEAUX_XFOIL, it, vacc=vx.VACC, profils=True)
                signature = cache.cle({'identite': identite_test, 'commandes': texte})
                chemin = os.path.join(dossier, 'tentatives', signature)
                os.makedirs(chemin)
                fichier = os.path.join(chemin, 'polaire.csv')
                polaire.to_csv(fichier, index=False)
                cache.enregistrer(chemin, 'cache.json', signature, ['polaire.csv'])
                fichiers.append(fichier)

        with patch.object(vx, 'CALCULS_XFOIL', dossier), \
                patch.object(vx, 'identite', return_value=identite_test), \
                patch.object(vx, 'serie', return_value=('serie_test', polaire)) as series, \
                patch.object(vx, 'tentative', side_effect=AssertionError('XFOIL lancé en lecture seule')):
            maillage, iterations = vx.calculs('xfoil_test', lecture_seule=True)
            assert len(maillage) == 2 * len(vx.NOMBRES)
            assert len(iterations) == 6 and (iterations.converges == 1).all()
            assert all(appel.kwargs['lecture_seule'] for appel in series.call_args_list)

            # Une sortie modifiée ou manquante doit être refusée, et non simulée.
            with open(fichiers[0], 'a', encoding='utf-8') as flux:
                flux.write('modification')
            try:
                vx.calculs('xfoil_test', lecture_seule=True)
            except RuntimeError as erreur:
                assert 'ITER=250' in str(erreur)
            else:
                raise AssertionError('Tentative modifiée acceptée en lecture seule')


# 6. Relance décroissante : préserver les résultats déjà convergés
def verifier_relance_decroissante():
    from pathlib import Path
    from unittest.mock import patch
    from etape_02_approche_theorique_numerique import e_relances_xfoil as relances
    with tempfile.TemporaryDirectory() as temporaire:
        dossier = Path(temporaire) / 'serie'
        dossier.mkdir()
        source = Path(temporaire) / 'tentative'
        source.mkdir()
        colonnes = ['Alpha', 'Cl', 'Cd', 'Cdp', 'Cm', 'Top_Xtr', 'Bot_Xtr']
        ancien = pd.DataFrame([[5.5, 0.67, .016, .009, -.002, .35, .95],
                               [6.5, 0.81, .018, .010, -.010, .28, .97]], columns=colonnes)
        ancien = ancien.assign(iterations_max=250, vacc=.01, tentative='initiale')
        ancien.to_csv(dossier / 'polaire.csv', index=False)
        (dossier / 'cp_06.5.csv').write_text('x,Cp\n0,1\n', encoding='utf-8')
        cache.enregistrer(dossier, 'cache.json', dossier.name, os.listdir(dossier), {'absents': [6.0]})
        nouveaux = pd.DataFrame([[6., .7352, .01693, .00977, -.0062, .3198, .9628],
                                 [6.5, .82, .018, .010, -.010, .28, .97]], columns=colonnes)
        (source / 'cp_06.0.csv').write_text('x,Cp\n0,1\n', encoding='utf-8')
        with patch.object(relances, 'grille', return_value=np.array([5.5, 6., 6.5])), \
                patch.object(relances, 'tentative', return_value=(str(source), nouveaux)) as appel:
            assert relances.completer_serie('xfoil_test', 216000, dossier) == 1
            assert appel.call_args.kwargs['angles'] == (6.5, 6.)
            assert appel.call_args.kwargs['vacc'] == 0
            table = pd.read_csv(dossier / 'polaire.csv')
            assert table.Alpha.tolist() == [5.5, 6., 6.5]
            pd.testing.assert_frame_equal(table[table.Alpha != 6.].reset_index(drop=True), ancien)
            assert table.loc[table.Alpha == 6., 'Cl'].item() == .7352
            assert (dossier / 'cp_06.0.csv').is_file()
            assert cache.lire(dossier, 'cache.json', dossier.name)['informations']['absents'] == []
            assert relances.completer_serie('xfoil_test', 216000, dossier) == 0
            assert appel.call_count == 1


# 7. Contrôles sur nos résultats réels
def integration(exe):
    from etape_01_approche_experimentale.d_statistiques import experimentales
    from etape_02_approche_theorique_numerique.e_relances_xfoil import completer
    actifs = preparer(exe)
    completer(exe, actifs)
    assert set(actifs) == {0, 216000, 677000}
    brutes = fichiers_mesures()
    assert len(brutes) == 99 and len({f.parent.name for f in brutes}) == 12
    coeff, cp, cobra, profil = experimentales(actifs)
    assert coeff.n.tolist() == [11, 5, 11, 6, 1, 11, 11, 3, 11, 1, 1, 11]
    assert len(cp) == 12 * 39 and len(profil) == 21
    assert coeff.loc[coeff.n == 1, 'Cl_std'].isna().all()
    assert cobra.n.item() == 12 and np.isfinite(cobra.Cd_std.item())
    np.testing.assert_allclose(cobra.Cd.item(), 0.0093260244, atol=1e-9)
    for r in REGIMES:
        table = read_polar(r)
        assert len(manquants(table)) == 0, f'Incidences XFOIL manquantes à Re={r}'
        zero = table[table.Alpha == 0].iloc[0]
        assert abs(zero.Cl) < 0.001 and abs(zero.Cm) < 0.001 and zero.Cd > 0
        assert abs(zero.Top_Xtr - zero.Bot_Xtr) < 0.001
        assert read_bl(r).shape[0] == PANNEAUX_XFOIL
        for a in grille():
            angle, distribution = read_cp(r, a)
            assert angle == a and len(distribution) == PANNEAUX_XFOIL
        pente = lift_slope(r)
        assert abs(solve_llt(pente, 30)[2] - solve_llt(pente, 60)[2]) < 1e-6
    assert len(read_polar(0)) == 41
    from etape_03_validation_numerique.c_convergence_llt import etudier, REFERENCE, SEUIL_LLT
    llt = etudier()
    assert len(llt) == 12 and set(llt.Re) == {216000, 677000}
    assert (llt.loc[llt.N_modes == REFERENCE, "erreur_pct"] == 0).all()
    assert (llt.loc[llt.N_modes == 30, "erreur_pct"] < SEUIL_LLT).all()
    assert np.isfinite(llt.erreur_pct).all()


# 8. Exécution indépendante
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Contrôles du projet AERO0001')
    parser.add_argument('--integration', action='store_true')
    parser.add_argument('--exe')
    args = parser.parse_args()
    verifier()
    verifier_ecarts_graphiques()
    verifier_cache()
    verifier_cp()
    verifier_convergence_cache()
    verifier_relance_decroissante()
    if args.integration:
        integration(executable(args.exe))
    print('Contrôles réussis.')
