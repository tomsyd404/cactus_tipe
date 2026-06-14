# -*- coding: utf-8 -*-
"""
Module de construction du cactus des coupes minimales d'un graphe.
Ce module implémente une approche basée sur l'algorithme de Karger-Stein pour l'identification des coupes
et l'algorithme de Karzanov-Timofeev pour la structuration en cactus.
"""
import networkx as nx
import matplotlib.pyplot as plt
import random
from itertools import combinations
from math import log

def contracter(graphe, k):
    """
    Réalise des contractions aléatoires pondérées du graphe jusqu'à atteindre k noeuds.
    Le choix de l'arête à contracter est proportionnel à son poids.
    """
    while graphe.number_of_nodes() > k:
        aretes = list(graphe.edges(data=True))
        poids = [d.get('weight', 1) for _, _, d in aretes]
        # Choix aléatoire : une arête lourde a plus de chances d'être contractée
        u, v, _ = random.choices(aretes, weights=poids, k=1)[0]
        # Fusion des métadonnées de groupe pour suivre les sommets consolidés
        graphe.nodes[u]['groupe'] = graphe.nodes[u]['groupe'] | graphe.nodes[v]['groupe']
        graphe = nx.contracted_nodes(graphe, u, v, self_loops=False)
    return graphe

def kargerStein(graphe):
    """
    Implémentation récursive de l'algorithme de Karger-Stein pour trouver une coupe minimale.
    Cette méthode est plus efficace que l'algorithme de Karger classique sur les grands graphes.
    """
    def calculerPoids(g):
        """Calcule la somme des poids des arêtes restantes dans le multigraphe."""
        return sum(d.get('weight', 1) for _, _, d in g.edges(data=True))

    def kargerRecursif(g):
        nombreSommets = g.number_of_nodes()
        if nombreSommets <= 6:
            return contracter(g, 2)
        # Facteur de réduction théorique (sqrt(2)) pour maximiser la probabilité de succès
        k = int(nombreSommets / 1.4142) + 1
        # Exploration de deux branches indépendantes de contraction
        res1 = kargerRecursif(contracter(g.copy(), k))
        res2 = kargerRecursif(contracter(g.copy(), k))
        return res1 if calculerPoids(res1) < calculerPoids(res2) else res2

    # Préparation du graphe pour le suivi des groupes de sommets
    grapheTravail = nx.MultiGraph(graphe)
    for n in grapheTravail.nodes(): grapheTravail.nodes[n]['groupe'] = {n}
    gFinal = kargerRecursif(grapheTravail)
    return calculerPoids(gFinal), frozenset(gFinal.nodes[list(gFinal.nodes())[0]]['groupe'])

def obtenirToutesCoupesMini(graphe):
    """
    Lance plusieurs itérations de Karger-Stein pour identifier l'ensemble 
    de toutes les coupes minimales avec une haute probabilité.
    """
    nombreSommets = graphe.number_of_nodes()
    # Estimation du nombre d'itérations nécessaires pour garantir la fiabilité
    iterations = int(2 * nombreSommets * nombreSommets * log(nombreSommets))
    valeurMin = float('inf')
    coupesUniques = set()
    sommetRef = min(graphe.nodes())
    tousSommets = frozenset(graphe.nodes())
    for _ in range(iterations):
        val, coupe = kargerStein(graphe)
        c_norm = tousSommets - coupe if sommetRef in coupe else coupe
        if val < valeurMin:
            valeurMin, coupesUniques = val, {c_norm}
        elif val == valeurMin:
            coupesUniques.add(c_norm)
    return valeurMin, list(coupesUniques)

def seCroisent(coupe1, coupe2, tousSommets):
    """
    Vérifie si deux coupes (ensembles de noeuds) se croisent.
    Deux coupes A et B se croisent si les quatre intersections suivantes sont non vides : A&B, A-B, B-A, et V-(A|B).
    """
    V = set(tousSommets)
    A, B = set(coupe1), set(coupe2)
    return (A & B) and (A - B) and (B - A) and (V - (A | B))

def construireCactusLocal(systemeCoupes, tousSommets, toutesCoupesGlobales):
    """
    Construit une structure locale (arbre ou cycle) pour un ensemble de coupes systemeCoupes.
    Si systemeCoupes n'a pas de croisement, la structure est un arbre.
    Si systemeCoupes contient des coupes qui se croisent, la structure tend vers un cycle.
    """
    signaturesSommets = {n: tuple(1 if n in c else 0 for c in systemeCoupes) for n in tousSommets}

    # Détermine si le système contient des croisements.
    possedeCroisement = False
    for coupe1, coupe2 in combinations(systemeCoupes, 2):
        if seCroisent(coupe1, coupe2, tousSommets):
            possedeCroisement = True
            break

    # Pour un système laminaire, on doit s'assurer que chaque coupe est représentée.
    # On ajoute des signatures "consistantes" (hubs potentiels) pour boucher les trous du cactus.
    toutesSignatures = []
    seenSigs = set()
    def ajouterSignature(sig):
        if sig not in seenSigs:
            toutesSignatures.append(sig)
            seenSigs.add(sig)

    # On commence par les signatures des sommets existants pour préserver l'ordre.
    for noeud in tousSommets:
        ajouterSignature(tuple(signaturesSommets[noeud]))

    if not possedeCroisement:
        # Signature de la base (zéro partout)
        ajouterSignature(tuple([0] * len(systemeCoupes)))
        # Pour chaque coupe, sa signature minimale "interne"
        for coupeA in systemeCoupes:
            sig = []
            for coupeB in systemeCoupes:
                sig.append(1 if coupeA.issubset(coupeB) else 0)
            ajouterSignature(tuple(sig))

    carteAtomes = {sig: [] for sig in toutesSignatures}
    for noeud, sigList in signaturesSommets.items():
        carteAtomes[tuple(sigList)].append(noeud)

    nombreAtomes = len(toutesSignatures)
    grapheLocal = nx.MultiGraph()
    for atome in range(nombreAtomes):
        grapheLocal.add_node(atome, vertices=set(carteAtomes[toutesSignatures[atome]]))

    if not possedeCroisement:
        # Construction d'un arbre pour les systèmes laminaires.
        # Chaque atome se connecte au plus petit sur-ensemble (parent).
        parents = {}
        for atome1 in range(nombreAtomes):
            parent = -1
            meilleurPoids = -1
            w1 = sum(toutesSignatures[atome1])
            for atome2 in range(nombreAtomes):
                if atome1 == atome2: continue
                w2 = sum(toutesSignatures[atome2])
                if w2 < w1 and all(toutesSignatures[atome2][k] <= toutesSignatures[atome1][k] for k in range(len(systemeCoupes))) and w2 > meilleurPoids:
                    meilleurPoids, parent = w2, atome2
            if parent != -1:
                grapheLocal.add_edge(parent, atome1)
            parents[atome1] = parent
        # Détermination des racines (noeuds sans ancêtre dans cette phase)
        racines = [atome for atome, parent in parents.items() if parent == -1]
        if len(racines) > 1:
            idPivot = nombreAtomes
            grapheLocal.add_node(idPivot, vertices=set())
            for racine in racines:
                grapheLocal.add_edge(idPivot, racine)
        elif len(racines) == 1:
            # Si l'atome racine représente une coupe et sert de jonction (degré >= 2),
            # on le transforme en hub (vide) et on déporte ses sommets dans une feuille.
            idRacine = racines[0]
            sommetsRacine = frozenset(grapheLocal.nodes[idRacine]['vertices'])
            V = frozenset(tousSommets)
            if grapheLocal.degree(idRacine) >= 2 and (sommetsRacine in toutesCoupesGlobales or (V - sommetsRacine) in toutesCoupesGlobales):
                idNouvelleFeuille = nombreAtomes
                grapheLocal.add_node(idNouvelleFeuille, vertices=set(sommetsRacine))
                grapheLocal.nodes[idRacine]['vertices'] = set()
                grapheLocal.add_edge(idRacine, idNouvelleFeuille)
    else:
        # Construction d'un cycle pour les systèmes croisés.
        actuel = 0
        visites = {0}
        chemin = [0]
        while len(visites) < nombreAtomes:
            meilleurSuivant = -1
            distMin = float('inf')
            for atome in range(nombreAtomes):
                if atome not in visites:
                    dist = sum(1 for a, b in zip(toutesSignatures[actuel], toutesSignatures[atome]) if a != b)
                    if dist < distMin:
                        distMin = dist
                        meilleurSuivant = atome
            if meilleurSuivant == -1: break
            chemin.append(meilleurSuivant)
            visites.add(meilleurSuivant)
            actuel = meilleurSuivant
        for i in range(len(chemin) - 1):
            grapheLocal.add_edge(chemin[i], chemin[i+1])
        if len(chemin) > 2:
            grapheLocal.add_edge(chemin[-1], chemin[0])
    return grapheLocal

def obtenirPremierNonVide(cactus, sommetDepart, sommetInterdit):
    """
    Parcourt le cactus en largeur (BFS) pour trouver le noeud le plus proche contenant au moins un sommet
    du graphe original. Utilisé pour reconnecter les arêtes lors de l'expansion du cactus.
    """
    file = [sommetDepart]
    visites = {sommetInterdit, sommetDepart}
    while file:
        actuel = file.pop(0)
        if cactus.nodes[actuel].get('vertices'):
            return actuel
        for voisin in cactus.neighbors(actuel):
            if voisin not in visites:
                visites.add(voisin)
                file.append(voisin)
    return None

def simplifierCactus(cactus):
    """
    Simplifie la topologie du cactus en éliminant les noeuds vides inutiles.
    - Supprime les feuilles vides.
    - Court-circuite les noeuds vides de degré 2 (transitoires).
    """
    modifie = True
    while modifie:
        modifie = False
        for noeud in list(cactus.nodes()):
            # Si le noeud ne contient pas d'atomes (sommets originaux)
            if not cactus.nodes[noeud].get('vertices'):
                deg = cactus.degree(noeud)
                if deg <= 2:
                    # deg <= 1 : Noeud vide isolé ou en bout de chaîne : inutile
                    # deg == 2 : Noeud vide servant de simple lien : on le remplace par une arête directe
                    if deg == 2:
                        voisins = list(cactus.neighbors(noeud))
                        cactus.add_edge(voisins[0], voisins[1])
                    cactus.remove_node(noeud)
                    modifie = True
                    break
    return cactus

def transformationYDelta(cactus):
    """
    Applique la transformation Y-Delta : remplace un hub vide de degré 3 par un triangle.
    La transformation Y -> Delta : si un noeud vide (hub) a exactement 3 voisins,
    on le supprime et on connecte ses 3 voisins en triangle.
    """
    modifie = True
    while modifie:
        modifie = False
        for noeud in list(cactus.nodes()):
            # Cherche un hub vide de degré exactement 3
            # Supprime le hub et crée un triangle entre les 3 voisins
            if not cactus.nodes[noeud].get('vertices') and cactus.degree(noeud) == 3:
                voisins = list(cactus.neighbors(noeud))
                a, b, c = voisins[0], voisins[1], voisins[2]
                assert not cactus.has_edge(a, b) and not cactus.has_edge(b, c) and not cactus.has_edge(a, c)
                cactus.remove_node(noeud)
                cactus.add_edge(a, b)
                cactus.add_edge(b, c)
                cactus.add_edge(a, c)
                modifie = True
                break
    return cactus

def construireCactus(graphe):
    """
    Fonction principale de construction du cactus des coupes minimales.
    Utilise l'algorithme de Karzanov-Timofeev : on commence par un noeud unique contenant tous les sommets,
    puis on raffine récursivement en fonction des coupes minimales identifiées.
    """
    if nx.number_of_selfloops(graphe) > 0 or not nx.is_connected(graphe):
        return nx.MultiGraph()

    if graphe.number_of_nodes() == 1:
        print("Cas spécial : graphe trivial.")
        cactus = nx.MultiGraph()
        cactus.add_node(0, vertices=set(graphe.nodes()))
        return cactus

    tousSommets = list(graphe.nodes())
    # 1. Identification de toutes les coupes minimales
    _, toutesCoupes = obtenirToutesCoupesMini(graphe)
    # Ordre de traitement basé sur un parcours BFS pour une expansion cohérente
    sommetsBFS = list(nx.bfs_tree(graphe, source=tousSommets[0]).nodes())
    # Initialisation du cactus avec un hub global
    cactus = nx.MultiGraph()
    cactus.add_node(0, vertices=set(tousSommets))

    # 2. Raffinement par éclatement des noeuds du cactus
    for sommet in sommetsBFS[::-1]:
        noeud = None
        # Trouver dans quel noeud du cactus actuel se trouve le sommet original
        for v in cactus.nodes():
            sommets = cactus.nodes[v].get('vertices', set())
            if sommet in sommets:
                noeud = v
                break
        sommets = cactus.nodes[noeud].get('vertices', set())
        if len(sommets) <= 1: continue
        # Filtrer les coupes qui séparent les sommets présents dans le noeud
        coupesActives = [coupe for coupe in toutesCoupes if (sommets & coupe) and (sommets - coupe)]
        if not coupesActives: continue
        # Identification des structures locales : on groupe les coupes qui se croisent
        composantes = []
        restant = set(range(len(coupesActives)))
        while restant:
            coupeIdx = restant.pop()
            composantes.append({coupeIdx})
            pile = [coupeIdx]
            while pile:
                coupeIdx1 = pile.pop()
                for coupeIdx2 in list(restant):
                    if seCroisent(coupesActives[coupeIdx1], coupesActives[coupeIdx2], tousSommets):
                        composantes[-1].add(coupeIdx2)
                        restant.remove(coupeIdx2)
                        pile.append(coupeIdx2)

        # Priorité : si un groupe de coupes forme un système croisé (cycle), on le traite en premier
        for composante in composantes:
            if len(composante) > 1:
                indicesSysteme = list(composante)
                break
        else:
            # Sinon, on traite le premier système laminaire disponible
            indicesSysteme = [list(composante)[0] for composante in composantes]

        systemeCoupes = [coupesActives[i] for i in indicesSysteme]
        # Génération du sous-graphe de cactus pour ce groupe de coupes
        cactusLocal = construireCactusLocal(systemeCoupes, tousSommets, set(toutesCoupes))
        aretesExternes = [(v, cactus.number_of_edges(noeud, v)) for v in cactus.neighbors(noeud)]
        # Intégration du cactus local dans le cactus global
        correspondance = {}
        sommetsActuels = list(cactus.nodes())
        idMax = max(sommetsActuels) if sommetsActuels else 0
        for nLocal in cactusLocal.nodes():
            nouvelId = idMax + nLocal + 1
            # Seuls les sommets qui appartenaient à u sont répartis dans les nouveaux noeuds
            nouveauxSommets = cactusLocal.nodes[nLocal]['vertices'] & cactus.nodes[noeud]['vertices']
            cactus.add_node(nouvelId, vertices=nouveauxSommets)
            correspondance[nLocal] = nouvelId
        
        for arete in cactusLocal.edges():
            cactus.add_edge(correspondance[arete[0]], correspondance[arete[1]])
            
        # Reconnexion des liens vers l'extérieur du bloc
        for v, nombre in aretesExternes:
            sommetW = v
            if v != noeud and not cactus.nodes[v].get('vertices'):
                sommetW = obtenirPremierNonVide(cactus, v, noeud)
            if sommetW is not None:
                ensembleW = cactus.nodes[sommetW]['vertices']
                quelconqueW = list(ensembleW)[0]
                for noeudLocal in cactusLocal.nodes():
                    if quelconqueW in cactusLocal.nodes[noeudLocal]['vertices']:
                        for _ in range(nombre):
                            cactus.add_edge(correspondance[noeudLocal], v)
                        break
        
        # Suppression du hub consolidé et nettoyage
        cactus.remove_node(noeud)
        cactus = simplifierCactus(cactus)
        cactus = transformationYDelta(cactus)

    # 3. Post-traitement : Extraction des sommets des moyeux (hubs) de degré > 2
    # Si un noeud contient un ensemble de sommets qui forme une coupe minimale,
    # mais qu'il possède un degré > 2 dans le cactus, il ne respecte plus la capacité lambda.
    # On déporte alors ces sommets dans une nouvelle feuille connectée au moyeu.
    sommetsActuels = list(cactus.nodes())
    if sommetsActuels:
        idMax = max(sommetsActuels)
        tousSommetsSet = frozenset(tousSommets)
        toutesCoupesSet = {frozenset(c) for c in toutesCoupes}
        for n in sommetsActuels:
            s = frozenset(cactus.nodes[n].get('vertices', []))
            if s and (s in toutesCoupesSet or (tousSommetsSet-s) in toutesCoupesSet) and cactus.degree(n) > 2:
                idMax += 1
                cactus.add_node(idMax, vertices=set(s))
                cactus.nodes[n]['vertices'] = set()
                cactus.add_edge(n, idMax)

    return cactus

def visualiserCactus(graphe, cactus, fichier, nb=False):
    plt.figure(figsize=(16, 8))
    labelDelta = 1 - min(graphe.nodes())

    # --- Affichage du Graphe Original ---
    plt.subplot(121)
    posG = nx.kamada_kawai_layout(graphe, weight=None)
    aretes = list(graphe.edges(data=True))
    poids = [d.get('weight', 1) for _, _, d in aretes]
    tousUnitaires = all(p == 1 for p in poids)
    if not tousUnitaires and poids:
        maxPoids = max(poids)
        largeurs = [1.5 + 4.5 * (p / maxPoids) for p in poids]
    else:
        largeurs = 2.0
    etiquettesNodes = {n: n + labelDelta for n in graphe.nodes()}
    
    node_color_g = 'lightgray' if nb else 'steelblue'
    font_color_g = 'black' if nb else 'white'
    edge_color_g = 'black' if nb else 'dimgray'
    
    nx.draw_networkx_nodes(graphe, posG, node_color=node_color_g, node_size=600, alpha=1.0 if nb else 0.9, edgecolors='black' if nb else None, linewidths=1 if nb else 0)
    nx.draw_networkx_edges(graphe, posG, edgelist=[(u, v) for u, v, d in aretes], edge_color=edge_color_g, alpha=1.0 if nb else 0.7, width=largeurs)
    nx.draw_networkx_labels(graphe, posG, etiquettesNodes, font_color=font_color_g, font_size=12, font_weight='bold')
    if not tousUnitaires:
        etiquettesAretes = {(u, v): d['weight'] for u, v, d in aretes if 'weight' in d}
        nx.draw_networkx_edge_labels(graphe, posG, edge_labels=etiquettesAretes, font_size=12, font_weight='bold')
    plt.title("Graphe Original", size=16, pad=20)
    plt.axis('off')
    
    # --- Affichage du Cactus ---
    plt.subplot(122)
    posC = nx.kamada_kawai_layout(cactus)
    etiquettesNodes = {n: ", ".join(map(str, [i + labelDelta for i in sorted(cactus.nodes[n].get('vertices', []))])) if cactus.nodes[n].get('vertices') else "" for n in cactus.nodes()}
    
    if nb:
        nodeColors = ['white' if not cactus.nodes[n].get('vertices') else 'lightgray' for n in cactus.nodes()]
        edge_color_c = 'black'
    else:
        nodeColors = ['lightcoral' if not cactus.nodes[n].get('vertices') else 'lightblue' for n in cactus.nodes()]
        edge_color_c = 'darkorange'
        
    nodeSizes = [600 + 300 * len(etiquettesNodes[n]) for n in cactus.nodes()]
    nx.draw_networkx_nodes(cactus, posC, node_color=nodeColors, node_size=nodeSizes, alpha=1.0 if nb else 0.9, edgecolors='black', linewidths=1)
    nx.draw_networkx_edges(cactus, posC, edge_color=edge_color_c, width=2, alpha=1.0 if nb else 0.7)
    nx.draw_networkx_labels(cactus, posC, etiquettesNodes, font_color='black', font_size=11, font_weight='bold')
    plt.title("Structure de Cactus des Coupes Minimales", size=16, pad=20)
    plt.axis('off')
    plt.tight_layout()
    plt.savefig(fichier, dpi=120)
    print(f"Cactus sauvegardé dans {fichier}")
    plt.close()

if __name__ == "__main__":
    # gSimple = nx.Graph([(1,2), (2,3), (3,1), (3,4)])
    # cSimple = construireCactus(gSimple)
    # visualiserCactus(gSimple, cSimple, "cactus_simple.png")
    # visualiserCactus(gSimple, cSimple, "cactus_simple_nb.png", nb=True)

    # gC4 = nx.cycle_graph(4)
    # cC4 = construireCactus(gC4)
    # visualiserCactus(gC4, cC4, "cactus_c4.png")
    # visualiserCactus(gC4, cC4, "cactus_c4_nb.png", nb=True)

    # gK5 = nx.complete_graph(5)
    # cK5 = construireCactus(gK5)
    # visualiserCactus(gK5, cK5, "cactus_k5.png")
    # visualiserCactus(gK5, cK5, "cactus_k5_nb.png", nb=True)

    # gW1 = nx.wheel_graph(6)
    # mapping = {i: i + 6 for i in range(6)}
    # gW2 = nx.relabel_nodes(nx.wheel_graph(6), mapping)
    # gDense = nx.compose(gW1, gW2)
    # gDense.add_edges_from([(0, 6), (1, 7), (2, 8)])
    # cDense = construireCactus(gDense)
    # visualiserCactus(gDense, cDense, "cactus_dense.png")
    # visualiserCactus(gDense, cDense, "cactus_dense_nb.png", nb=True)

    # gPondere = nx.Graph()
    # gPondere.add_weighted_edges_from([(1, 2, 10), (2, 3, 10), (3, 1, 10), (4, 5, 10), (5, 6, 10), (6, 4, 10), (1, 4, 1)])
    # cPondere = construireCactus(gPondere)
    # visualiserCactus(gPondere, cPondere, "cactus_pondere.png")
    # visualiserCactus(gPondere, cPondere, "cactus_pondere_nb.png", nb=True)

    # gPondere2 = nx.Graph()
    # gPondere2.add_weighted_edges_from([(1, 2, 1), (2, 3, 1), (3, 1, 1), (4, 5, 1), (5, 6, 1), (6, 4, 1), (1, 4, 2)])
    # cPondere2 = construireCactus(gPondere2)
    # visualiserCactus(gPondere2, cPondere2, "cactus_pondere2.png")
    # visualiserCactus(gPondere2, cPondere2, "cactus_pondere2_nb.png", nb=True)

    # gExemple = nx.Graph() # Exemple Brandes-Cornelson-Wagner (2001)
    # gExemple.add_weighted_edges_from([(1, 6, 2), (1, 7, 2), (1, 8, 2), (2, 3, 2), (2, 7, 2), (3, 5, 1), (3, 7, 1), (4, 8, 1), (4, 11, 2), (4, 14, 1), (5, 11, 1), (5, 12, 2), (6, 7, 2), (6, 10, 1), (8, 9, 2), (8, 14, 1), (9, 10, 2), (10, 11, 1), (12, 13, 2), (13, 14, 2)])
    # cExemple = construireCactus(gExemple)
    # visualiserCactus(gExemple, cExemple, "cactus_exemple.png")
    # visualiserCactus(gExemple, cExemple, "cactus_exemple_nb.png", nb=True)

    # gPal1 = nx.Graph()
    # gPal1.add_weighted_edges_from([(1, 2, 1), (1, 7, 2), (1, 8, 1), (2, 3, 3), (2, 4, 1), (2, 8, 1), (3, 4, 1), (4, 5, 2), (5, 6, 1), (5, 8, 1), (6, 7, 2), (6, 8, 1)])
    # cPal1 = construireCactus(gPal1)
    # visualiserCactus(gPal1, cPal1, "cactus_pal1.png")
    # visualiserCactus(gPal1, cPal1, "cactus_pal1_nb.png", nb=True)

    # gPal2 = nx.Graph()
    # gPal2.add_weighted_edges_from([(1, 2, 1), (1, 3, 1), (1, 5, 1), (2, 3, 1), (2, 5, 1), (3, 4, 1), (4, 5, 1), (4, 6, 1), (5, 6, 2)])
    # cPal2 = construireCactus(gPal2)
    # visualiserCactus(gPal2, cPal2, "cactus_pal2.png")
    # visualiserCactus(gPal2, cPal2, "cactus_pal2_nb.png", nb=True)

    # # --- NOUVEL EXEMPLE : DOUBLE REPRÉSENTATION ---
    # gDouble = nx.Graph()
    # gDouble.add_weighted_edges_from([(1, 2, 10), (2, 3, 10), (3, 1, 10), (4, 5, 10), (5, 6, 10), (6, 4, 10), (1, 4, 1), (2, 5, 1)])
    # cDouble = construireCactus(gDouble)
    # visualiserCactus(gDouble, cDouble, "cactus_double.png")
    # visualiserCactus(gDouble, cDouble, "cactus_double_nb.png", nb=True)

    # # --- EXEMPLE : NOEUD VIRTUEL PARTAGÉ ---
    # gVirtual = nx.Graph()
    # gVirtual.add_weighted_edges_from([(1,2,10), (3,4,10), (5,6,10), (7,8,10)])
    # gVirtual.add_edges_from([(0,1), (0,3), (0,5), (0,7)])
    # gVirtual.add_edges_from([(1,3), (5,7)])
    # cVirtual = construireCactus(gVirtual)
    # visualiserCactus(gVirtual, cVirtual, "cactus_virtual.png")
    # visualiserCactus(gVirtual, cVirtual, "cactus_virtual_nb.png", nb=True)

    # # --- EXEMPLE : FIGURE-8 AVEC NOEUD VIRTUEL ---
    # gHuit = nx.Graph()
    # for i in range(4):
    #     base = i * 3 + 1
    #     gHuit.add_weighted_edges_from([(base, base+1, 20), (base+1, base+2, 20), (base+2, base, 20)])
    # gHuit.add_edges_from([(1, 4), (4, 7), (7, 10), (10, 1)])
    # gHuit.add_edges_from([(1, 7), (4, 10)])
    # for u, v in gHuit.edges():
    #     if 'weight' not in gHuit[u][v]: gHuit[u][v]['weight'] = 2
    # cHuit = construireCactus(gHuit)
    # visualiserCactus(gHuit, cHuit, "cactus_huit.png")
    # visualiserCactus(gHuit, cHuit, "cactus_huit_nb.png", nb=True)

    # # --- EXEMPLE : FIGURE-8 ASYMÉTRIQUE (IMAGE USER) ---
    # gHuitAsym = nx.Graph()
    # # On définit les cliques (on utilise les IDs de votre image)
    # cliques_id = [14, 13, 12, 5, 11, 4]
    # for c in cliques_id:
    #     base = c * 10
    #     gHuitAsym.add_weighted_edges_from([(base, base+1, 20), (base+1, base+2, 20), (base+2, base, 20)])

    # # On forme le cycle du haut : Hub - 14 - 13 - 12 - 5 - Hub
    # gHuitAsym.add_edges_from([(14*10, 13*10), (13*10, 12*10), (12*10, 5*10)])
    
    # # On forme le cycle du bas : Hub - 11 - 4 - Hub
    # gHuitAsym.add_edges_from([(11*10, 4*10)])
    
    # # La jonction centrale (Hub virtuel) par croisement
    # gHuitAsym.add_edges_from([(14*10, 11*10), (14*10, 4*10), (5*10, 11*10), (5*10, 4*10)])
    
    # # Poids unitaires pour k=2
    # for u, v in gHuitAsym.edges():
    #     if 'weight' not in gHuitAsym[u][v]: gHuitAsym[u][v]['weight'] = 1

    # cHuitAsym = construireCactus(gHuitAsym)
    # visualiserCactus(gHuitAsym, cHuitAsym, "cactus_asym.png")
    # visualiserCactus(gHuitAsym, cHuitAsym, "cactus_asym_nb.png", nb=True)

    # --- EXEMPLE : HUB VIRTUEL PUR ---
    gHub = nx.Graph()
    cliques_hub = [1, 2, 3, 4]
    for c in cliques_hub:
        base = c * 10
        gHub.add_weighted_edges_from([(base, base+1, 20), (base+1, base+2, 20), (base+2, base, 20)])
    tetes = [c * 10 for c in cliques_hub]
    for u, v in combinations(tetes, 2):
        gHub.add_edge(u, v, weight=1)
    cCactusHub = construireCactus(gHub)
    visualiserCactus(gHub, cCactusHub, "cactus_hub.png")

    # --- EXEMPLE : FIGURE-8 AVEC NOEUD VIRTUEL (6 CLIQUES) ---
    gHuitFinal = nx.Graph()
    for i in range(1, 7):
        base = i * 10
        gHuitFinal.add_weighted_edges_from([(base, base+1, 20), (base+1, base+2, 20), (base+2, base, 20)])
    gHuitFinal.add_edges_from([(0, 10), (0, 20), (10, 30), (20, 30)])
    gHuitFinal.add_edges_from([(0, 40), (0, 50), (40, 60), (50, 60)])
    gHuitFinal.add_edges_from([(10, 40), (20, 50)], weight=1)
    for u, v in gHuitFinal.edges():
        if 'weight' not in gHuitFinal[u][v]: gHuitFinal[u][v]['weight'] = 1
    cHuitFinal = construireCactus(gHuitFinal)
    visualiserCactus(gHuitFinal, cHuitFinal, "cactus_huit_virtuel.png")

    # --- EXEMPLE PROPOSÉ PAR L'UTILISATEUR ---
    gUser = nx.Graph()
    # 6 et 7 remplacent A et B
    gUser.add_edges_from([(1, 6), (1, 7), (2, 6), (2, 7)]) 
    gUser.add_edges_from([(3, 6), (3, 7), (4, 6), (4, 7)]) 
    gUser.add_edges_from([(6, 5), (7, 5)])
    for u, v in gUser.edges():
        gUser[u][v]['weight'] = 1
    cUser = construireCactus(gUser)
    visualiserCactus(gUser, cUser, "cactus_user.png")