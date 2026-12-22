# Recense les points XFOIL absents et la sensibilité de la traînée expérimentale.
import numpy as np
from etape_02_approche_theorique_numerique.c_xfoil import read_polar, manquants
from outils_communs.parametres import REGIMES
from etape_01_approche_experimentale.c_coefficients_et_sillage import projection


# 1. Contrôles de cohérence
def verifier(coefficients):
    for r in REGIMES:
        print(f'Re = {r}')
        print('  Angles absents à Ncrit = 9 (deg)', manquants(read_polar(r)))
    for ligne in coefficients[coefficients.Cdp < 0].itertuples():
        angles = ligne.eff + np.array([-1, -0.5, 0, 0.5, 1])
        valeurs = projection(ligne.Cn, ligne.Ca, angles)[1]
        print(f'Cdp à Re = {ligne.regime}, {ligne.angle:g} deg pour un décalage de -1 à +1 deg par 0.5 deg', valeurs.round(5))
