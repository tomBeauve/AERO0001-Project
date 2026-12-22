# Ces constantes décrivent la soufflerie TS2 et le NACA 0018 du PS5.
# Le même contour sert au volume de blocage et à la méthode des panneaux.
import os
import numpy as np


# 1. Dimensions et propriétés de l'air
DOSSIER = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(DOSSIER, 'etape_01_approche_experimentale', 'donnees')
CHORD = 0.45   # Corde (m)
SPAN = 1.08    # Envergure physique (m)
Z_TAPS = 0.545 # Hauteur des prises (m)

AR_EFF = 2 * SPAN / CHORD # Plateau assimilé à un plan de symétrie
S_TS2 = 2.5 * 1.8         # Section de la veine (m2)
K1 = 0.52                 # Facteur de blocage
RHO = 1.225               # Masse volumique (kg/m3)
NU = 1.81e-5 / RHO        # Viscosité cinématique (m2/s)


# 2. Conditions retenues
REGIMES = ('2.16e5', '6.77e5')
ANGLES = (0, 5, 10, 15, 18, 20)
PANNEAUX = 320       # Hess-Smith
PANNEAUX_XFOIL = 320 # Maillage visqueux validé séparément
REYNOLDS_XFOIL = tuple(int(float(r)) for r in REGIMES) # Deux Reynolds expérimentaux corrigés
PAS_XFOIL = 0.5
ALPHA_MAX_XFOIL = 20.0
ITER_XFOIL = 250
ITER_RELANCE = 500
VACC = 0.01
CALCULS_XFOIL = os.path.join(DOSSIER, 'calculs_xfoil')
MODES = 30
NCRIT = 9 # Hypothèse de transition commune aux calculs visqueux
SEUIL = 0.01
integrer = np.trapezoid if hasattr(np, 'trapezoid') else np.trapz


# 3. Demi-épaisseur en fonction de x/c
def epaisseur(x, corde):
    return 5 * 0.18 * corde * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3537 * x**2 + 0.2843 * x**3 - 0.1015 * x**4)
