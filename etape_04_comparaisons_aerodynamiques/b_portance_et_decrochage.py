# Compare les coefficients de portance pour analyser la zone linéaire et
# l’évolution à grande incidence, avec les mesures corrigées.
from outils_communs.style_graphiques import charge


# 1. Portance en fonction de l’incidence
def portance(coeff):
    charge(coeff, 'Cl', 'Lift', r'$C_l$ [-]')
