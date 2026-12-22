# Modifications par rapport à la version finale de Romain

Référence : `AERO0001_Final_v4.zip`. Ce document reprend uniquement les changements apportés à partir de cette version, et non l'ensemble de la démarche du projet.

## 1. Données expérimentales

- Intégration des fichiers `.dat` bruts des 12 groupes directement dans le dépôt, sans archive ZIP à fournir. Exploitation de ces données au lieu des seuls 6 essais de pression et de l'unique sillage du groupe 9 : 83 essais de pression et 12 traversées Cobra sont désormais traités.
- Conservation des incidences géométriques 0, 5, 10, 15, 18 et 20 deg aux deux Reynolds. Les incidences négatives et 22 deg ne sont pas utilisées.
- Calcul des coefficients pour chaque essai après correction, puis calcul de la moyenne et de l'écart-type d'échantillon. Les barres représentent ± un écart-type d'échantillon lorsqu'il atteint 2 % de l'amplitude de l'axe concerné avant l'ajout des barres (axe horizontal pour le sillage). Sur les résultats vérifiés, aucune barre n'atteint ce seuil de lisibilité. Les statistiques sont intégralement conservées dans les résultats ; ce constat indique une faible dispersion à l'échelle des figures, sans constituer un test de significativité ni prouver l'exactitude des instruments. Une mesure unique n'a pas d'écart-type estimable.
- Passage de 6 à 12 distributions de pression Cp et représentation du sillage moyen avec les dispersions disponibles.

## 2. Géométrie

- Harmonisation du profil NACA 0018 avec le Problem Set 5 : coefficient -0,3537 au lieu de -0,3516 pour le terme en x/c au carré, avec bord de fuite fermé selon la formule du PS5.
- Utilisation de cette même géométrie pour le calcul du volume de blocage, Hess-Smith et XFOIL. La formule de correction du blocage reste celle utilisée par Romain.

## 3. Simulations XFOIL

- Automatisation des calculs non visqueux et visqueux à partir du dépôt, au lieu de lire des fichiers XFOIL déjà calculés.
- Grille commune de 0 à 20 deg par 0,5 deg : calcul non visqueux et simulations visqueuses à Re = 216 000 et 677 000, en conservant Ncrit = 9.
- Comparaison des Cp à l'incidence simulée convergée la plus proche de l'incidence effective expérimentale, sans dépasser un écart de 0,25 deg.
- Ajout de l'étude de convergence du maillage visqueux : 320 noeuds retenus, premier maillage testé présentant des écarts inférieurs à 1 % sur Cl, Cd et Cdp par rapport à 360 noeuds, aux deux Reynolds à 15 deg.
- Ajout d'une étude de convergence du solveur : plafond initial de 250 itérations, relances ciblées à 500 et VACC = 0 si nécessaire, sans réduire le pas. Sur les résultats vérifiés sous Linux, passage de 40/41 et 37/41 incidences présentes dans les anciennes polaires entre 0 et 20 deg à 41/41 pour chaque Reynolds.
- Ajout d'une dernière relance en incidence décroissante depuis le point supérieur. Le test Windows à Re = 216 000, de 6,5 à 6 deg avec 500 itérations et VACC = 0, a fourni le point auparavant manquant (Cl = 0,7352 ; Cd = 0,01693). Le lancement suivant de `main.py` réutilise cette tentative locale pour compléter la polaire sans remplacer les autres points convergés.
- Deux nouveaux graphiques justifient le maillage et la récupération des points manquants (figures 11 et 12). Ces contrôles numériques ne garantissent pas la validité physique des résultats après décrochage.

## 4. Correction 3D

- La formulation LLT linéaire locale de Romain est conservée. La pente de portance de chaque Reynolds provient désormais des polaires XFOIL recalculées par notre dépôt.
- Ajout d'une étude de convergence du nombre de modes impairs de Fourier, avec 60 modes comme référence : à 30 modes, erreur relative inférieure à 0,001 % aux deux Reynolds à 10 deg. Le choix de 30 modes de Romain est donc conservé et justifié (figure 13).

## 5. Graphiques et organisation du code

- Séparation des figures regroupées de Romain en graphiques individuels (avec reprise des titres et légendes du profil instrumenté et de l'incidence induite), adaptation aux moyennes expérimentales et ajout de la comparaison XFOIL non visqueux au moment. Les autres représentations scientifiques de Romain sont conservées.
- Harmonisation des couleurs des Reynolds avec Romain (faible Reynolds orange, haut Reynolds bleu) et de la présentation suivant le prompt Code (police 18, titres et légendes en anglais, unités, grille, PNG 300 dpi), avec un total de 30 graphiques incluant les trois nouvelles études de convergence (maillage visqueux séparé en deux images). Les marqueurs de séparation, transition et recollement sur Cf sont conservés.
- Réorganisation des scripts Python et ajout d'un cache local : un premier lancement recalcule les résultats et les figures; les lancements suivants réutilisent les sorties valides. Une modification exclusivement graphique ne relance pas XFOIL.

La théorie du profil mince, la méthode de Hess-Smith (320 panneaux et convergence à 5 deg), la correction LLT linéaire, les méthodes de Thwaites et Michel et la méthode du déficit de quantité de mouvement du sillage existaient déjà dans la version de Romain. Elles ne constituent pas de nouvelles méthodes ajoutées au projet.

Pour les détails des résultats et les limites des méthodes, voir [README.md](README.md).

## Résultats synthétiques des nouvelles études de convergence

Écarts relatifs à 15 deg par rapport à 360 noeuds :

| Reynolds | Noeuds | Cl | Cd | Cdp |
| --- | ---: | ---: | ---: | ---: |
| 216 000 | 160 | 2,547 % | 3,028 % | 2,004 % |
| 216 000 | 320 | 0,308 % | 0,334 % | 0,295 % |
| 677 000 | 160 | 1,151 % | 0,689 % | 7,119 % |
| 677 000 | 320 | 0,147 % | 0,125 % | 0,662 % |

| Plafond du solveur | Re = 216 000 | Re = 677 000 |
| --- | ---: | ---: |
| 250 itérations | 41/41 | 40/41 |
| 500 itérations | 41/41 | 40/41 |
| Série après relance ciblée avec VACC = 0 | 41/41 | 41/41 |

À 30 modes, les erreurs relatives sur l'incidence induite sont de 0,000077 % et 0,000104 % par rapport à 60 modes. Les 320 noeuds constituent un compromis à 15 deg, pas une preuve d'indépendance du maillage sur toute la polaire. Les erreurs ne sont pas monotones à 340 noeuds. La convergence numérique ne garantit pas la fidélité physique après séparation. Les résultats proviennent de XFOIL 6.99 sous Linux; vérifier localement les éventuelles différences de compilation.

## Réorganisation finale

- Les scripts sont classés en quatre étapes scientifiques, les fonctions communes sont isolées, et `graphes.py` centralise les 30 images dans `graphes/`.
- Le guide et les résumés de convergence ont été intégrés à la documentation conservée. Les fichiers non utilisés ont été retirés; les sources et l'exécutable XFOIL utiles restent disponibles. Les équations et paramètres scientifiques n'ont pas changé.
