# AERO0001 | Aérodynamique du NACA 0018

Le projet recalcule les mesures en soufflerie et les compare à la théorie du profil mince, Hess-Smith, XFOIL et aux méthodes de Thwaites et Michel. Aucune sortie numérique d'un autre groupe n'est requise. L'arborescence suit les étapes scientifiques du projet.

## Démarrage (Windows)

1. Cloner ou télécharger le dépôt. Les mesures brutes originales des 12 groupes sont déjà incluses dans `etape_01_approche_experimentale/donnees/group_*/` : aucune archive à télécharger, extraire ou déposer. Les 99 fichiers `.dat` sont conservés sans modification; seuls les 83 essais de pression et 12 sillages retenus sont utilisés. Les tests à 22 deg et aux incidences négatives restent exclus des analyses.
2. Ouvrir PowerShell dans le dossier contenant `main.py` (Python 3.10 ou plus récent).

```powershell
python -m pip install numpy pandas matplotlib
python main.py
```

Le programme utilise `etape_02_approche_theorique_numerique/XFOIL/xfoil.exe`. On peut indiquer un autre exécutable avec `--exe "C:\XFOIL\xfoil.exe"`, ou définir `XFOIL_EXE`. Sous Linux, utiliser XFOIL 6.99 compatible avec le mode sans affichage. Les essais ont été réalisés avec XFOIL 6.99 compilé sous Linux; l'exécutable Windows est fourni mais n'a pas été exécuté ici. Les fichiers CPWR sont lus selon leur format (x,Cp ou x,y,Cp, en-têtes supplémentaires sous Windows) et comparés au maillage PSAV. Après mise à jour du lecteur, `python main.py --no-show` reconvertit les sorties brutes des anciennes tentatives compatibles, sans effacer le cache ni relancer le solveur si les entrées sont identiques.

## Lancer uniquement les figures

```powershell
python graphes.py                # Générer ou réafficher les 30 PNG
python graphes.py --no-show       # Sans ouvrir de fenêtres
python graphes.py --force         # Régénérer uniquement les images
```

`graphes.py` ne lance pas XFOIL, ne recalcule pas les corrections expérimentales et réutilise les tableaux de convergence valides. Si seuls les tableaux de synthèse sont absents ou périmés, il les reconstruit à partir des séries et tentatives XFOIL vérifiées et des polaires en cache (LLT), sans relancer XFOIL. Si un calcul numérique manque réellement, lancer `python main.py --no-show` sans `--force`. Les fonctions graphiques de convergence se trouvent dans `etape_03_validation_numerique/e_figures_convergence.py` : leur mise en forme est indépendante du cache des calculs. Pour reconstruire des images manquantes, il évalue les courbes théoriques Hess-Smith et Thwaites/Michel nécessaires aux tracés; les PNG valides sont simplement relus. La mise en forme commune suit Code.docx : dimensions adaptées, police 18, graduations documentées, unités, grille, légendes, PNG 300 dpi et marges ajustées.

## Organisation du code

| Dossier | Fichiers et rôle |
| --- | --- |
| `etape_01_approche_experimentale/` | `a_correction_blocage.py` : volume et blocage; `b_correction_3d.py` : LLT; `c_coefficients_et_sillage.py` : traitement individuel; `d_statistiques.py` : moyennes et écarts-types; `e_figures_experimentales.py` : profil et correction. |
| `etape_02_approche_theorique_numerique/` | `a_profil_mince.py`, `b_hess_smith.py`, `c_xfoil.py` (simulations et lecture des polaires), `d_thwaites_michel.py`, `e_relances_xfoil.py` (récupération des incidences manquantes depuis une incidence supérieure). |
| `etape_03_validation_numerique/` | `a_convergence_hess_smith.py`, `b_convergence_xfoil_visqueux.py`, `c_convergence_llt.py`, `d_controles_physiques.py`, `e_figures_convergence.py`. |
| `etape_04_comparaisons_aerodynamiques/` | `a_pression_et_moment.py`, `b_portance_et_decrochage.py`, `c_couche_limite_et_transition.py`, `d_trainee_et_sillage.py`, `e_reynolds_et_finesse.py`. |
| `outils_communs/` | `parametres.py`, `cache.py`, `compatibilite_cache.json` (empreintes de migration), `style_graphiques.py`, `tests.py`. |
| `main.py` | Point d'entrée global. XFOIL doit précéder les corrections expérimentales, car la LLT utilise la pente de portance de XFOIL. |
| `graphes.py` | Inventaire, génération et affichage des figures selon les étapes scientifiques. |
| [MODIFICATIONS.md](MODIFICATIONS.md) | Différences par rapport à la version finale de Romain et résultats des études de convergence. |

## Exécutions indépendantes et cache

```powershell
python main.py --no-show
python main.py --force
python -m outils_communs.tests --integration
python -m etape_02_approche_theorique_numerique.c_xfoil
python -m etape_03_validation_numerique.a_convergence_hess_smith
python -m etape_03_validation_numerique.b_convergence_xfoil_visqueux
python -m etape_03_validation_numerique.c_convergence_llt
```

Les quatre dernières commandes sont indépendantes des mesures brutes de soufflerie. Le cache vérifie les empreintes des fichiers, de l'exécutable, des paramètres, des données et des sources concernées. Les calculs de l'ancienne organisation sont réutilisés si leurs signatures correspondent exactement aux empreintes de migration vérifiées; sinon seuls les résultats invalidés sont reconstruits. Ne pas effacer les anciens caches si l'on souhaite les réutiliser. Les nouveaux graphes sont enregistrés dans `graphes/` et les anciens PNG de `graphiques/` ne sont pas utilisés; on peut supprimer cet ancien dossier local après vérification.

- `calculs_xfoil/` : tentatives, commandes, journaux, polaires, profils, diagnostics et séries retenues.
- `resultats/` : six tableaux expérimentaux et trois tableaux de convergence.
- `graphes/` : les 30 PNG et leur manifeste d'intégrité. La convergence du maillage est enregistrée séparément pour les deux Reynolds (`11_xfoil_convergence_2.16e5.png` et `11_xfoil_convergence_6.77e5.png`), avec les mêmes échelles. L'affichage suit l'ordre scientifique.

Ces sorties calculées sont locales et ignorées par Git; les mesures brutes sont versionnées dans le dossier expérimental. Aucune GitHub Action n'est nécessaire.

## Paramètres retenus

- NACA 0018 du PS5, bord de fuite fermé (coefficient -0,3537).
- Hess-Smith : 320 panneaux. LLT : 30 modes impairs.
- XFOIL : 320 noeuds, Ncrit = 9 en visqueux, Reynolds 216 000 et 677 000, 41 incidences de 0 à 20 deg par 0,5 deg. Re = 0 en non visqueux (pas de Ncrit).
- 250 itérations, relances ciblées à 500 sans réduire le pas, VACC = 0 si nécessaire; seules les lignes enregistrées avec PACC sont acceptées. Si un point reste absent, `main.py` essaie aussi de revenir depuis l'incidence supérieure convergée au même pas. Une tentative décroissante déjà enregistrée est réutilisée sans relancer XFOIL.

## Interprétation scientifique des résultats

## 1. Dispositif et corrections (slides 1 à 3)

Figures 01 et 02. Les 39 prises sont situées à 0,545 m de la base et décrivent une section de l'aile. Le débit traverse une veine partiellement occupée par le modèle; le blocage solide corrige la vitesse de référence avec le volume du profil. Le plateau sert séparément à modéliser l'aile par symétrie dans la correction 3D (allongement effectif 4,8).

L'incidence induite incline le vent local. L'incidence effective est l'incidence géométrique moins l'incidence induite. La LLT utilise la pente des polaires XFOIL visqueuses propres à chaque Reynolds : la comparaison avec XFOIL n'est donc pas entièrement indépendante. À grande incidence cette correction linéaire devient approximative. Les points à 20 deg géométriques portent une marque d'extrapolation.

Les 83 essais de pression retenus (45 à faible Reynolds et 38 à haut Reynolds) sont filtrés à 0, 5, 10, 15, 18 et 20 deg. Les incidences négatives et 22 deg sont exclues conformément au périmètre décidé. Les 12 sillages sont traités séparément avant moyenne.

## 2. Validation numérique (figures 03, 04, 11, 12, 13)

Hess-Smith : à 5 deg, comparer Cl obtenu par l'intégration de pression et par Kutta-Joukowski pour 40, 80, 160, 320, 640 panneaux. Le résidu de traînée non visqueuse diminue. La comparaison Cp à 7,5 deg avec XFOIL non visqueux utilise la même géométrie PS5 fermée. 

LLT : `c_convergence_llt.py` calcule l'incidence induite locale à 10 deg d'incidence géométrique, avec 5, 10, 20, 30, 40 et 60 modes impairs, en utilisant les pentes 2D de chaque Reynolds expérimental. La figure 13 représente l'erreur relative par rapport à 60 modes en échelle logarithmique (l'erreur exactement nulle à 60 modes n'est pas tracée). Les erreurs à 30 modes sont d'environ 0,000077 % et 0,000104 %, inférieures au seuil numérique choisi de 0,001 %. 30 est le premier nombre testé satisfaisant ce seuil aux deux Reynolds. Ce choix conservateur n'est pas une exigence du cours ni une preuve de validité physique de la correction 3D. La LLT est linéaire : en changeant l'incidence géométrique non nulle, l'erreur relative conserve la même valeur. Les 30 modes correspondent aux indices de Fourier impairs de 1 à 59.

XFOIL visqueux : le fichier `b_convergence_xfoil_visqueux.py` teste 100, 160, 240, 320, 340, 350, 360 noeuds, uniquement pour les deux Reynolds expérimentaux, Ncrit = 9, 0 à 20 deg par 0,5 deg. La figure 11 compare les écarts relatifs de Cl, Cd et Cdp à 15 deg par rapport à 360 noeuds, avec un seuil de 1 %. Cette valeur de référence est un maillage fin, pas une solution exacte. La figure 12 compare le nombre de points acceptés à 250, à 500 et après les relances ciblées à 500 avec VACC = 0 si nécessaire. Les deux premiers résultats correspondent à des balayages complets, le dernier à la série assemblée après relances. Toute ligne manquante est signalée; un point n'est pas extrapolé artificiellement. Le seuil relatif de maillage est un choix d'analyse, distinct du seuil d'affichage statistique.

320 noeuds est le premier maillage testé dont les trois coefficients sont simultanément à moins de 1 % de la référence à 15 deg, pour les deux Reynolds. Le Cdp au faible Reynolds présente toutefois une oscillation à 340 noeuds; ce test à une incidence ne démontre pas une indépendance parfaite du maillage sur toute la polaire. 250 est un plafond, pas le nombre d'itérations réalisées. Les points acceptés sont conservés lorsqu'on réessaie un point manquant à 500, puis éventuellement avec VACC = 0. L'utilisation de ce dernier est justifiée dans le [manuel XFOIL](https://web.mit.edu/drela/Public/web/xfoil/xfoil_doc.txt) : le seuil de termes négligés dans le système de Newton n'affecte pas la solution finale convergée. Les 41 points (0, 0,5, ... 20 deg) sont des incidences distinctes, pas des panneaux. Avec le binaire Linux testé, on obtient 82 points sur 82 pour les deux Reynolds expérimentaux, après relances. Le journal Windows du premier lancement indique 40/41 au faible Reynolds (6 deg absent) et 41/41 au haut Reynolds; la couverture réelle est à lire dans les diagnostics et le graphique des itérations, sans fabriquer de point manquant.

La qualité physique est ensuite confrontée aux mesures : symétrie à alpha nul, traînée positive, transitions admissibles, évolution des pressions et du frottement. La convergence n'est pas une garantie de validité après séparation. Les polaires brutes, journaux et diagnostics sont dans `calculs_xfoil/`. Les effets du Reynolds sont comparés directement dans les figures de portance, de traînée, de transition et de finesse; les autres Reynolds ne sont plus simulés ni utilisés.

## 3. Pression et moment (slide 4)

Figures 05 et 06_Cm. La dépression extrados apparaît en haut de l'axe Cp inversé. Pour toutes les incidences expérimentales retenues, le programme cherche la distribution XFOIL convergée la plus proche de l'incidence effective sur la grille de 0,5 deg; il ne la superpose pas si l'écart dépasse 0,25 deg. Hess-Smith est calculé à la même incidence lorsqu'une distribution XFOIL est tracée. Les marqueurs indiquent les transitions de la polaire. Le moment résulte de l'intégration des pressions avec le bras de levier par rapport au quart de corde. Les pressions proches du bord d'attaque peuvent beaucoup changer avec l'incidence. La moyenne des minima individuels peut différer du minimum de la courbe Cp moyenne.

## 4. Portance et décrochage (slide 5)

Figure 06_Cl. La théorie du profil mince donne Cl = 2 pi alpha en radians et Cm au quart de corde nul. Hess-Smith tient compte de l'épaisseur mais ignore le décollement visqueux. Comparer les pentes au début puis la perte de portance. Le maximum expérimental échantillonné est à 18 deg géométriques; avec un seul essai à 18 deg et des angles espacés, la position exacte du décrochage est indéterminée. XFOIL peut surestimer la portance quand le profil expérimental décroche. Ne pas supprimer un résultat seulement parce qu'il diffère de l'expérience.

## 5. Couche limite (slide 6)

Figures 07. Thwaites décrit la couche limite supposée laminaire sur la vitesse extérieure donnée par Hess-Smith. À vitesse adimensionnelle imposée, le Reynolds disparaît du critère de séparation. La courbe de séparation est hypothétique si la couche restait laminaire; si Michel prédit une transition avant cette zone, elle n'est pas une séparation turbulente réelle. Michel n'est pas prolongé au-delà de la séparation laminaire. XFOIL prédira la transition attachée ou séparée selon son modèle. À x/c = 1, pas de transition avant le bord de fuite. Le passage de Cf positif à négatif indique une séparation, et le retour à positif un recollement éventuel. Sur le graphe de Cf, les triangles identifient les séparations (vers le bas) et les recollements (vers le haut) lorsque les zéros sont encadrés; les losanges identifient la transition. Les courbes à alpha nul permettent de comparer l'apparition de la bulle au faible Reynolds et son absence éventuelle au haut Reynolds.

## 6. Traînée et sillage (slide 7)

Figures 06_Cdp et 08. La projection de traînée de pression combine des contributions qui peuvent presque se compenser. Les valeurs négatives mesurées ne sont pas arbitrairement corrigées; les sensibilités diagnostiques à l'incidence sont imprimées. Pour le sillage, la vitesse extérieure est estimée pour |y| >= 0,03 m. Le déficit de quantité de mouvement donne Cd sous hypothèses de pression rétablie et d'écoulement localement 2D. Les 12 intégrales donnent environ 0,009326 en moyenne, écart-type 0,0000874 et Re moyen 689 751. La station de mesure et le Reynolds diffèrent du cas XFOIL 677 000. La soustraction des deux mesures expérimentales de traînée (pression et totale) ne donne pas un frottement fiable. La décomposition XFOIL estime le frottement par Cd-Cdp; si le résultat est négatif, elle est signalée comme incohérente et n'est pas tracée comme frottement.

## 7. Reynolds, finesse et conclusions (slides 8 et 9)

Figures 09 et 06_Cl (ainsi que 06_Cdp et 07 pour les effets du Reynolds). La finesse utilise Cd total, et demeure principalement numérique (la mesure Cobra couvre une condition). Le Ncrit est fixé à 9, hypothèse de transition pour la soufflerie, et les deux Reynolds expérimentaux sont calculés au même pas de 0,5 deg. Les absences interrompent les courbes et ne prouvent pas le décrochage. La meilleure méthode dépend de la grandeur et du domaine de validité. Discuter la portée de la théorie potentielle, de la couche limite attachée et de la séparation. L'écart-type des répétitions n'est pas l'incertitude expérimentale totale.

## Lecture des tableaux

Dans `resultats/`, `essais.csv` et `traversees.csv` gardent les calculs individuels, `coefficients.csv` les charges, `pressions.csv` les Cp, `cobra.csv` les intégrales, `profil_cobra.csv` les vitesses normalisées à même position. Les angles sont en degrés, les vitesses en m/s, la coordonnée y du sillage en m et les coordonnées des prises en fractions de corde. Les colonnes `_std` contiennent les écarts-types d'échantillon; une case vide indique un essai unique. Les barres représentent ± un écart-type lorsque s >= 2 % de l'amplitude de l'axe concerné, évaluée après le tracé des courbes et avant les barres. Pour le sillage, le critère utilise l'axe horizontal. Sur les résultats vérifiés, aucune barre n'atteint ce seuil ; il s'agit d'un filtre de visibilité, non d'un test de significativité. Les écarts-types restent disponibles dans les CSV et caractérisent la répétabilité, pas l'exactitude instrumentale. Les barres sont tracées devant les marqueurs; si nécessaire, les axes automatiques s'élargissent pour représenter toute la barre. Le seuil actif est `SEUIL_GRAPHIQUE` dans `style_graphiques.py`; l'ancienne fonction `barres` de `d_statistiques.py` et le seuil historique `SEUIL` ne sont plus utilisés pour les figures. Ils sont laissés en place pour ne pas invalider les anciens caches de calcul. Les deux tables `xfoil_convergence_*.csv` documentent la validation XFOIL. `llt_convergence.csv` conserve le nombre de modes, la pente 2D, l’incidence induite, sa référence et l’erreur relative.
