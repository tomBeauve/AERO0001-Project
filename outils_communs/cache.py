# Un cache est réutilisé uniquement si ses entrées et tous ses fichiers sont
# identiques. Les manifestes JSON permettent de vérifier et reproduire les calculs.
import hashlib
import json
import os
import tempfile


# 1. Empreintes des données et réglages
def empreinte(fichier):
    h = hashlib.sha256()
    with open(fichier, 'rb') as flux:
        for bloc in iter(lambda: flux.read(1024 * 1024), b''):
            h.update(bloc)
    return h.hexdigest()

def cle(entrees):
    texte = json.dumps(entrees, sort_keys=True, ensure_ascii=False)
    return hashlib.sha256(texte.encode('utf-8')).hexdigest()

def sources(dossier, noms):
    return {nom: empreinte(os.path.join(dossier, nom)) for nom in noms}


# 2. Contrôle du manifeste et écriture atomique
def lire(dossier, nom, signature):
    try:
        with open(os.path.join(dossier, nom), encoding='utf-8') as flux:
            manifeste = json.load(flux)
        if manifeste['signature'] != signature or not manifeste['fichiers']:
            return None
        for fichier, sha in manifeste['fichiers'].items():
            if empreinte(os.path.join(dossier, fichier)) != sha:
                return None
        return manifeste
    except (OSError, KeyError, ValueError, TypeError):
        return None

def enregistrer(dossier, nom, signature, fichiers, informations=None):
    os.makedirs(dossier, exist_ok=True)
    manifeste = {'signature': signature, 'fichiers': sources(dossier, sorted(fichiers)), 'informations': informations or {}}
    fd, temporaire = tempfile.mkstemp(dir=dossier, prefix='.cache_', suffix='.tmp')
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as flux:
            json.dump(manifeste, flux, ensure_ascii=False, indent=2)
        os.replace(temporaire, os.path.join(dossier, nom))
    finally:
        if os.path.exists(temporaire):
            os.remove(temporaire)
    return manifeste


# 3. Compatibilité des caches créés avant la réorganisation
def sources_calcul(dossier, noms, groupe):
    actuelles = sources(dossier, noms)
    try:
        with open(os.path.join(os.path.dirname(__file__), 'compatibilite_cache.json'), encoding='utf-8') as flux:
            ancien = json.load(flux)[groupe]
        if actuelles == ancien['apres']:
            return ancien['avant']
        # Git peut écrire les scripts avec des fins de ligne CRLF sous Windows.
        if actuelles == ancien.get('apres_crlf'):
            return ancien['avant_crlf']
    except (OSError, KeyError, ValueError, TypeError):
        pass
    return actuelles
