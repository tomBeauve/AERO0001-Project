# Lance XFOIL sur le profil PS5 fermé, conserve les seuls points acceptés
# par le solveur et relance les lacunes sans changer le pas d'incidence.
# Chaque tentative est mise en cache avec son exécutable, sa géométrie,
# ses commandes et ses sorties vérifiées. Aucune polaire externe n'est lue.
import argparse
import json
import os
import re
import shutil
import subprocess
import tempfile
from functools import lru_cache
import numpy as np
import pandas as pd
from outils_communs import cache
from outils_communs.parametres import (DOSSIER, CALCULS_XFOIL, PANNEAUX_XFOIL, REYNOLDS_XFOIL,
                        NCRIT, VACC, ITER_XFOIL, ITER_RELANCE, PAS_XFOIL, ALPHA_MAX_XFOIL, epaisseur)


# 1. Lecture des fichiers bruts écrits par XFOIL
COLONNES = ['Alpha', 'Cl', 'Cd', 'Cdp', 'Cm', 'Top_Xtr', 'Bot_Xtr']
SERIES = {}

def lire_brut(nom):
    lignes = []
    actif = False
    with open(nom, encoding='utf-8-sig') as fichier:
        for ligne in fichier:
            champs = ligne.split()
            if champs[:7] == ['alpha', 'CL', 'CD', 'CDp', 'CM', 'Top_Xtr', 'Bot_Xtr']:
                actif = True
            elif actif and champs and not champs[0].startswith('---'):
                if len(champs) < 7:
                    raise ValueError(f'Ligne incomplète dans {nom}')
                lignes.append([float(valeur) for valeur in champs[:7]])
    table = pd.DataFrame(lignes, columns=COLONNES, dtype=float).sort_values('Alpha')
    if not actif or table.Alpha.duplicated().any() or not np.isfinite(table.to_numpy()).all():
        raise ValueError(f'Polaire invalide dans {nom}')
    return table


def grille():
    return np.arange(0, ALPHA_MAX_XFOIL + 0.001, PAS_XFOIL)

def manquants(table, pas=PAS_XFOIL):
    return np.setdiff1d(np.arange(0, ALPHA_MAX_XFOIL + 0.001, pas), table.Alpha.round(5))


# 2. Lecture des séries générées et validées par le lanceur
def configurer(series):
    SERIES.clear()
    SERIES.update(series)

def dossier_serie(regime):
    cle = int(float(regime))
    if cle not in SERIES:
        raise RuntimeError(f'Série XFOIL {cle} non préparée. Lancer main.py.')
    return SERIES[cle]

def read_polar(regime):
    table = pd.read_csv(os.path.join(dossier_serie(regime), 'polaire.csv'))[COLONNES]
    if table.empty or table.Alpha.duplicated().any() or not np.isfinite(table.to_numpy()).all():
        raise ValueError(f'Polaire XFOIL invalide pour Re = {regime}')
    return table.sort_values('Alpha')

def read_cp(regime, angle):
    dossier = dossier_serie(regime)
    disponibles = [(float(nom[3:-4]), nom) for nom in os.listdir(dossier) if nom.startswith('cp_') and nom.endswith('.csv')]
    if not disponibles:
        raise FileNotFoundError(f'Pas de distribution Cp lisible pour Re = {regime}. Voir les messages CPWR et les journaux XFOIL.')
    incidence, nom = min(disponibles, key=lambda a: (abs(a[0] - angle), a[0]))
    return incidence, pd.read_csv(os.path.join(dossier, nom))

def read_bl(regime, angle=0):
    return pd.read_csv(os.path.join(dossier_serie(regime), f'bl_{angle:04.1f}.csv'))


# 3. Exécutable et géométrie commune à Hess-Smith
def executable(chemin=None):
    local = os.path.join(DOSSIER, 'etape_02_approche_theorique_numerique', 'XFOIL', 'xfoil.exe')
    choix = chemin or os.environ.get('XFOIL_EXE') or (local if os.name == 'nt' and os.path.isfile(local) else 'xfoil')
    exe = shutil.which(choix)
    if not exe:
        raise FileNotFoundError('XFOIL absent : utiliser --exe CHEMIN ou définir XFOIL_EXE.')
    return os.path.abspath(exe)

def geometrie():
    beta = np.linspace(0, np.pi, 201)
    x = (1 - np.cos(beta)) / 2
    y = epaisseur(x, 1.0)
    y[[0, -1]] = 0
    contour = np.column_stack([np.r_[x[::-1], x[1:]], np.r_[y[::-1], -y[1:]]])
    return 'NACA 0018 PS5 bord de fuite ferme\n' + '\n'.join(f'{a:.12f} {b:.12f}' for a, b in contour) + '\n'

@lru_cache(maxsize=None)
def identite(exe):
    # Le fichier est immuable durant un lancement; un nouveau lancement le relit.
    return {'exe': cache.empreinte(exe), 'geometrie': cache.cle(geometrie()),
            'sources': cache.sources_calcul(DOSSIER, ['etape_02_approche_theorique_numerique/c_xfoil.py', 'outils_communs/cache.py', 'outils_communs/parametres.py'], 'xfoil')}


# 4. Commandes ALFA successives : une ligne par incidence, même pas de 0,5 degré
def commandes(reynolds, points, iterations, angles=None, vacc=VACC, profils=True):
    angles = grille() if angles is None else angles
    lignes = ['PLOP', 'G', '', 'LOAD profil.dat', 'PPAR', f'N {points}', '', '', 'PANE', 'PSAV maillage.dat', 'OPER']
    if reynolds:
        lignes.extend([f'VISC {reynolds}', 'MACH 0', 'VPAR', f'N {NCRIT}', f'VACC {vacc}', ''])
    lignes.extend([f'ITER {iterations}', 'PACC', 'calcul.polar', ''])
    for angle in angles:
        lignes.append(f'ALFA {angle:.1f}')
        if profils:
            lignes.append(f'CPWR cp_{angle:04.1f}.dat')
            if reynolds and angle == 0:
                lignes.append(f'DUMP bl_{angle:04.1f}.dat')
    lignes.extend(['PACC', '', 'QUIT', ''])
    return '\n'.join(lignes)

def lire_cp_brut(fichier, points, maillage=None):
    # CPWR peut écrire x,Cp (Linux) ou x,y,Cp (Windows). Le binaire Windows
    # fourni possède aussi un en-tête Alfa/Re/Xflap,Yflap et le nom du profil.
    # Accepter ces en-têtes et la fin DOS, sans ignorer de ligne numérique.
    with open(fichier, encoding='utf-8-sig', errors='strict') as flux:
        texte = flux.read().rstrip(' \t\r\n\x1a')
    lignes = []
    for ligne in texte.splitlines():
        ligne = ligne.strip()
        if not ligne or ligne.startswith('#'):
            continue
        if not lignes:
            if ligne.startswith('NACA 0018 PS5'):
                continue
            if re.match(r'Alfa\s*=.*\bRe\s*=', ligne, re.IGNORECASE):
                continue
            if re.fullmatch(r'x(?:[ ,\t]+y)?[ ,\t]+cp', ligne, re.IGNORECASE):
                continue
        lignes.append(ligne.replace(',', ' ').replace('D', 'E').replace('d', 'e'))
    a = np.loadtxt(lignes, ndmin=2)
    if a.shape not in ((points, 2), (points, 3)) or not np.isfinite(a).all():
        raise ValueError(f'{a.shape} valeurs lues ; attendu : {points} lignes et 2 ou 3 colonnes finies')
    # Vérifier l'ordre des points et la géométrie, indépendamment du format.
    if maillage is not None:
        coords = a[:, :-1]
        if not np.allclose(coords, maillage[:, :coords.shape[1]], rtol=0, atol=1e-5):
            raise ValueError('Les coordonnées de CPWR ne correspondent pas au maillage PSAV')
    return pd.DataFrame({'x': a[:, 0], 'Cp': a[:, -1]})

def lire_bl_brut(fichier, points, reynolds, angle, transition):
    with open(fichier, encoding='utf-8', errors='replace') as flux:
        brut = [ligne.split()[:8] for ligne in list(flux)[1:] if len(ligne.split()) >= 8]
    a = np.array(brut, dtype=float)[:points]
    if a.shape != (points, 8) or not np.isfinite(a).all():
        raise ValueError(f'Couche limite invalide : {fichier}')
    bord = a[:, 1].argmin()
    table = pd.DataFrame(a[:, 1:], columns=['x', 'y', 'Ue_Uinf', 'Dstar', 'Theta', 'Cf', 'H'])
    table['side'] = np.where(np.arange(points) <= bord, 'upper', 'lower')
    table['Xtr'] = np.where(table.side == 'upper', transition.Top_Xtr, transition.Bot_Xtr)
    table['Re'], table['Alpha'] = reynolds, angle
    return table


# 5. Conversion et validation des sorties brutes d'une tentative
# Les données CPWR/DUMP ne sont utilisées que pour une incidence écrite par PACC.
def traiter_tentative(travail, signature, reynolds, points, iterations, angles, vacc, profils, etat):
    try:
        maillage = np.loadtxt(os.path.join(travail, 'maillage.dat'))
        if maillage.shape != (points, 2) or not np.isfinite(maillage).all():
            raise ValueError('Nombre de noeuds différent de celui demandé.')
    except (OSError, ValueError) as erreur:
        raise RuntimeError(f'Maillage XFOIL invalide : {travail}/journal.txt') from erreur
    nom_polaire = os.path.join(travail, 'calcul.polar')
    if os.path.isfile(nom_polaire):
        table = lire_brut(nom_polaire)
    else:
        table = pd.DataFrame(columns=COLONNES, dtype=float)
    if not set(table.Alpha).issubset(set(angles)):
        raise ValueError(f'Incidences inattendues : {travail}')
    # Seules les lignes enregistrées par PACC sont convergées; les sorties
    # CPWR et DUMP issues d'un point absent ne sont jamais réutilisées.
    table.to_csv(os.path.join(travail, 'polaire.csv'), index=False)
    for ligne in table.itertuples():
        a = ligne.Alpha
        cp = os.path.join(travail, f'cp_{a:04.1f}.dat')
        bl = os.path.join(travail, f'bl_{a:04.1f}.dat')
        if profils and os.path.isfile(cp):
            try:
                lire_cp_brut(cp, points, maillage).to_csv(cp[:-4] + '.csv', index=False)
            except (OSError, ValueError) as erreur:
                print(f'Cp écarté à {a:g}° : {cp} ({erreur})')
        elif profils:
            print(f'Cp absent à {a:g}° : {cp}')
        if profils and reynolds and a == 0 and os.path.isfile(bl):
            try:
                lire_bl_brut(bl, points, reynolds, a, ligne).to_csv(bl[:-4] + '.csv', index=False)
            except (OSError, ValueError) as erreur:
                print(f'Cf écarté à {a:g}° : {bl} ({erreur})')
    fichiers = [nom for nom in os.listdir(travail) if nom.endswith(('.csv', '.dat')) or nom in ('commandes.txt', 'journal.txt', 'calcul.polar')]
    cache.enregistrer(travail, 'cache.json', signature, fichiers,
                      {'Re': reynolds, 'points': points, 'iterations': iterations, 'vacc': vacc, 'angles': list(angles),
                       'etat': etat, 'absents': sorted(set(angles) - set(table.Alpha))})
    return table


def recuperer_tentative(exe, texte, racine, travail):
    # Les anciennes signatures ne sont autorisées que si la géométrie,
    # le solveur, les commandes et les paramètres sont inchangés.
    # Les anciennes polaires et fichiers PSAV doivent passer le contrôle SHA.
    # Les profils bruts sont relus et contrôlés contre PSAV.
    try:
        with open(os.path.join(DOSSIER, 'outils_communs', 'compatibilite_cache.json'), encoding='utf-8') as flux:
            ancien = json.load(flux)['xfoil']
    except (OSError, KeyError, ValueError):
        return None
    fichiers = ['outils_communs/cache.py', 'outils_communs/parametres.py']
    actuels = cache.sources(DOSSIER, fichiers)
    identites = []
    for suffixe in ('', '_crlf'):
        apres = ancien['apres' + suffixe]
        if all(actuels[nom] == apres[nom] for nom in fichiers):
            identites.extend([ancien['avant' + suffixe], apres])
    for sources in identites:
        ancienne = dict(identite(exe), sources=sources)
        cle = cache.cle({'identite': ancienne, 'commandes': texte})
        origine = os.path.join(racine, cle)
        manifeste = cache.lire(origine, 'cache.json', cle)
        if not manifeste:
            continue
        # Même fichier de commandes, mêmes réglages et même exécutable.
        with open(os.path.join(origine, 'commandes.txt'), encoding='ascii') as flux:
            if flux.read() != texte:
                continue
        # Ne pas recopier des CSV dérivés : ils sont régénérés depuis les .dat.
        for nom in os.listdir(origine):
            if nom.endswith('.dat') or nom in ('commandes.txt', 'journal.txt', 'calcul.polar'):
                shutil.copyfile(os.path.join(origine, nom), os.path.join(travail, nom))
        return manifeste['informations']['etat']
    return None


# 6. Une tentative indépendante, avec journal et fichiers vérifiés
def tentative(exe, reynolds, points, iterations, angles=None, vacc=VACC, profils=True, force=False):
    angles = tuple(float(a) for a in (grille() if angles is None else angles))
    texte = commandes(reynolds, points, iterations, angles, vacc, profils)
    signature = cache.cle({'identite': identite(exe), 'commandes': texte})
    racine = os.path.join(CALCULS_XFOIL, 'tentatives')
    dossier = os.path.join(racine, signature)
    if not force and cache.lire(dossier, 'cache.json', signature):
        return dossier, pd.read_csv(os.path.join(dossier, 'polaire.csv'))
    os.makedirs(racine, exist_ok=True)
    travail = tempfile.mkdtemp(prefix='essai_', dir=racine)
    etat_ancien = recuperer_tentative(exe, texte, racine, travail) if not force else None
    if etat_ancien is not None:
        print(f'Récupération des sorties XFOIL : Re={reynolds}, N={points}, ITER={iterations}, {len(angles)} angles', flush=True)
        table = traiter_tentative(travail, signature, reynolds, points, iterations, angles, vacc, profils, etat_ancien)
        if os.path.isdir(dossier):
            shutil.rmtree(dossier)
        os.replace(travail, dossier)
        return dossier, table
    print(f'XFOIL Re={reynolds}, N={points}, ITER={iterations}, VACC={vacc}, {len(angles)} angles', flush=True)
    with open(os.path.join(travail, 'profil.dat'), 'w', encoding='ascii') as flux:
        flux.write(geometrie())
    with open(os.path.join(travail, 'commandes.txt'), 'w', encoding='ascii') as flux:
        flux.write(texte)
    etat = 'termine'
    with open(os.path.join(travail, 'journal.txt'), 'w', encoding='utf-8') as journal:
        try:
            execution = subprocess.run([exe], cwd=travail, input=texte, text=True, stdout=journal,
                                       stderr=subprocess.STDOUT, timeout=90 if len(angles) > 3 else 30,
                                       env=dict(os.environ, GFORTRAN_UNBUFFERED_ALL='1'))
            if execution.returncode:
                etat = f'sortie_{execution.returncode}'
        except subprocess.TimeoutExpired:
            etat = 'delai_depasse'
    with open(os.path.join(travail, 'journal.txt'), encoding='utf-8', errors='replace') as flux:
        journal = flux.read()
    if 'BL array overflow' in journal:
        etat = 'depassement_tableau'
    if 'XFOIL' not in journal:
        raise RuntimeError(f'XFOIL non lancé : {travail}/journal.txt')
    table = traiter_tentative(travail, signature, reynolds, points, iterations, angles, vacc, profils, etat)
    if os.path.isdir(dossier):
        shutil.rmtree(dossier)
    os.replace(travail, dossier)
    return dossier, table


# 7. Série retenue : préserver les points convergés et récupérer les manquants
def serie(exe, reynolds, points=PANNEAUX_XFOIL, profils=True, force=False, lecture_seule=False):
    angles = tuple(grille())
    signature = cache.cle({'identite': identite(exe), 'Re': reynolds, 'points': points, 'angles': angles,
                           'Ncrit': NCRIT, 'vacc': VACC, 'iterations': [ITER_XFOIL, ITER_RELANCE], 'profils': profils})
    racine = os.path.join(CALCULS_XFOIL, 'series')
    dossier = os.path.join(racine, signature)
    if not force and cache.lire(dossier, 'cache.json', signature):
        print(f'Série XFOIL en cache : Re={reynolds}, N={points}')
        return dossier, pd.read_csv(os.path.join(dossier, 'polaire.csv'))
    if lecture_seule:
        raise RuntimeError(f'Série XFOIL absente ou périmée pour Re={reynolds}, N={points}. Lancer main.py.')
    os.makedirs(racine, exist_ok=True)
    travail = tempfile.mkdtemp(prefix='serie_', dir=racine)
    base, table = tentative(exe, reynolds, points, ITER_XFOIL, angles, VACC, profils, force)
    tables = [table.assign(iterations_max=ITER_XFOIL, vacc=VACC, tentative=os.path.basename(base))]
    acquis = {float(a): base for a in table.Alpha}
    for angle in angles:
        if angle in acquis or not reynolds:
            continue
        # Un démarrage depuis une incidence voisine garde le pas de 0,5°.
        voisins = sorted(acquis, key=lambda a: abs(a - angle))
        voisin = voisins[0] if voisins and abs(voisins[0] - angle) == PAS_XFOIL else None
        sequence = (voisin, angle) if voisin is not None else (angle,)
        essais = list(dict.fromkeys([(VACC, sequence), (0.0, sequence), (0.0, (angle,))]))
        for vacc, chemin in essais:
            essai, nouveaux = tentative(exe, reynolds, points, ITER_RELANCE, chemin, vacc, profils, force)
            if angle in nouveaux.Alpha.values:
                ligne = nouveaux[nouveaux.Alpha == angle].assign(iterations_max=ITER_RELANCE, vacc=vacc, tentative=os.path.basename(essai))
                tables.append(ligne)
                acquis[angle] = essai
                break
    table = pd.concat(tables, ignore_index=True).sort_values('Alpha')
    if table.empty:
        raise RuntimeError(f'Aucun point accepté pour Re={reynolds}, N={points}; voir les journaux XFOIL.')
    table.to_csv(os.path.join(travail, 'polaire.csv'), index=False)
    for angle, source in acquis.items():
        for prefixe in ('cp', 'bl'):
            nom = f'{prefixe}_{angle:04.1f}.csv'
            if os.path.isfile(os.path.join(source, nom)):
                shutil.copyfile(os.path.join(source, nom), os.path.join(travail, nom))
    diagnostic = pd.DataFrame({'Alpha': angles}).merge(table, on='Alpha', how='left')
    diagnostic['etat'] = np.where(diagnostic.Cl.isna(), 'absent', 'converge')
    if reynolds:
        douteux = ((diagnostic.Cd <= 0) | (diagnostic.Cdp > diagnostic.Cd) |
                   ~diagnostic.Top_Xtr.between(0, 1) | ~diagnostic.Bot_Xtr.between(0, 1)) & diagnostic.Cl.notna()
        diagnostic.loc[douteux, 'etat'] = 'coherence_a_verifier'
    diagnostic.to_csv(os.path.join(travail, 'diagnostic.csv'), index=False)
    cache.enregistrer(travail, 'cache.json', signature, os.listdir(travail),
                      {'Re': reynolds, 'points': points, 'source_initiale': os.path.basename(base),
                       'absents': manquants(table).tolist()})
    if os.path.isdir(dossier):
        shutil.rmtree(dossier)
    os.replace(travail, dossier)
    print(f'Re={reynolds}, N={points} : {len(table)}/{len(angles)} acceptés; absents {manquants(table).tolist()}')
    return dossier, table


# 8. Préparation de toutes les séries utilisées dans les figures
def preparer(exe, force=False, lecture_seule=False):
    dossiers = {}
    for re in (0, *REYNOLDS_XFOIL):
        profils = re in (0, 216000, 677000)
        dossiers[re], _ = serie(exe, re, profils=profils, force=force, lecture_seule=lecture_seule)
        if profils:
            fichiers = os.listdir(dossiers[re])
            if not any(nom.startswith('cp_') and nom.endswith('.csv') for nom in fichiers):
                raise RuntimeError(f'Aucun Cp lisible pour Re={re}. Consulter les erreurs CPWR ci-dessus avant de lancer les graphes.')
            if re and 'bl_00.0.csv' not in fichiers:
                raise RuntimeError(f'Couche limite absente à 0° pour Re={re}. Consulter les erreurs DUMP.')
    configurer(dossiers)
    return dossiers

def main():
    parser = argparse.ArgumentParser(description='Simulations XFOIL indépendantes avec cache')
    parser.add_argument('--exe')
    parser.add_argument('--force', action='store_true')
    args = parser.parse_args()
    preparer(executable(args.exe), args.force)

if __name__ == '__main__':
    main()
