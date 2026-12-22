# Calcule le volume du NACA 0018, puis la correction de blocage solide.
import numpy as np
from outils_communs.parametres import CHORD, SPAN, K1, S_TS2, epaisseur, integrer


# 1. Intégration du volume et correction de vitesse
xc = np.linspace(0, 1, 5000)
VOLUME = 2 * integrer(epaisseur(xc, CHORD), xc * CHORD) * SPAN
BLOCAGE = K1 * VOLUME / S_TS2**1.5
