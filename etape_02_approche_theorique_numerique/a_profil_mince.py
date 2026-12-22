# La théorie du profil mince donne la portance linéaire et le moment nul
# au quart de corde pour le NACA 0018 symétrique.
import numpy as np


# 1. Coefficients aérodynamiques
def portance(angles):
    return 2 * np.pi * np.deg2rad(angles)

def moment(angles):
    return np.zeros_like(angles)
