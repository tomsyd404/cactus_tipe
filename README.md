# Représentation Cactus des Coupes Minimales (TIPE 2026)

Ce dépôt rassemble les rapports, diaporamas et travaux de recherche présentés dans le cadre du **TIPE d'Informatique (Filière MPI, Session 2026)** sur la **représentation cactus des coupes minimales** d'un graphe.

Le projet étudie le théorème de Dinitz-Karzanov-Lomonosov (DKL, 1976), qui établit que l'ensemble de *toutes* les coupes minimales d'un graphe non orienté (pouvant être en nombre exponentiel $O(2^n)$) peut être encodé de manière compacte dans une structure de **cactus** comportant seulement $O(n)$ sommets et arêtes.

---

## Rapports et Diaporamas (Focus Principal)

Les principaux livrables du TIPE sont répartis dans les répertoires suivants :

### 1. Rapports Écrits (ENS) — [`report_ens/`](file:///c:/cygwin64/home/Donghua/cactus_tipe/report_ens/)
Ce dossier contient la rédaction théorique et expérimentale du sujet destinée aux Écoles Normales Supérieures :
*   **[Rapport Standard (TIPE.pdf)](file:///c:/cygwin64/home/Donghua/cactus_tipe/report_ens/TIPE.pdf)** : Version de 7 pages synthétisant les résultats et démonstrations principales (Lemme Fondamental de parité de $k$, Algorithme de Karger-Stein, construction de Karzanov-Timofeev).
*   **[Rapport Complet (TIPE_full.pdf)](file:///c:/cygwin64/home/Donghua/cactus_tipe/report_ens/TIPE_full.pdf)** : Version étendue de 11 pages contenant l'intégralité des preuves mathématiques détaillées, des développements limités heuristiques sur les probabilités de succès de contraction, et des détails de transition topologique (tels que la transformation $Y-\Delta$).
*   *Sources LaTeX* : [`TIPE.tex`](file:///c:/cygwin64/home/Donghua/cactus_tipe/report_ens/TIPE.tex) et [`TIPE_full.tex`](file:///c:/cygwin64/home/Donghua/cactus_tipe/report_ens/TIPE_full.tex).

### 2. Présentation ENS — [`slides_ens/`](file:///c:/cygwin64/home/Donghua/cactus_tipe/slides_ens/)
Diapositives Beamer destinées à l'oral d'admission des ENS :
*   **[Présentation ENS (slides.pdf)](file:///c:/cygwin64/home/Donghua/cactus_tipe/slides_ens/slides.pdf)** : Présentation de 20 pages mettant l'accent sur la rigueur théorique, la justification heuristique des changements de variables probabilistes, et l'explication géométrique des représentations (notamment les cas de non-unicité et les hubs virtuels).
*   *Source LaTeX* : [`slides.tex`](file:///c:/cygwin64/home/Donghua/cactus_tipe/slides_ens/slides.tex).

### 3. Présentation Mines-Télécom — [`slides_mines/`](file:///c:/cygwin64/home/Donghua/cactus_tipe/slides_mines/)
Diapositives Beamer optimisées pour le format et les exigences de l'oral Mines-Télécom :
*   **[Présentation Mines-Télécom (slides.pdf)](file:///c:/cygwin64/home/Donghua/cactus_tipe/slides_mines/slides.pdf)** : Diaporama de 26 pages conçu pour une présentation fluide et rythmée, incluant des étapes de construction pas-à-pas illustrées pour un cactus $C_4$ et des visualisations détaillées pour l'algorithme de Karzanov-Timofeev (merge step).
*   *Source LaTeX* : [`slides.tex`](file:///c:/cygwin64/home/Donghua/cactus_tipe/slides_mines/slides.tex).

---

## Compilation des Documents LaTeX

Toutes les figures de graphes et de cactus sont centralisées dans le dossier [`my_images/`](file:///c:/cygwin64/home/Donghua/cactus_tipe/my_images/). 
Pour recompiler correctement les sources LaTeX à l'aide de `pdflatex`, vous devez inclure le dossier racine dans la recherche d'images.

Depuis le dossier du document que vous souhaitez compiler (`report_ens`, `slides_ens` ou `slides_mines`), exécutez la commande suivante :

```bash
pdflatex -interaction=nonstopmode -include-directory=".." <nom_du_fichier>.tex
```

*Remarque : Il est conseillé de lancer la compilation deux fois afin de résoudre correctement la table des matières, les liens hyperref et les références croisées.*

---

## Implémentation Python (Support Technique) — [`cactus.py`](file:///c:/cygwin64/home/Donghua/cactus_tipe/cactus.py)

Le code Python sert de support expérimental pour valider les modèles et générer les figures. Il implémente :
1.  **Recherche des coupes** : Algorithme probabiliste de Karger-Stein avec contractions d'arêtes pondérées ($O(n^2 \log n)$).
2.  **Génération du cactus** : Algorithme de Karzanov-Timofeev (1986) pour l'intégration et la fusion progressive des coupes.
3.  **Visualisation** : Rendu des graphes originaux côte-à-côte avec leurs cactus via `NetworkX` et `Matplotlib`.

Pour exécuter le script et régénérer l'ensemble des figures de démonstration :
```bash
pip install networkx matplotlib
python cactus.py
```

---

## Références Bibliographiques Principales

1.  **[DKL76]** E. A. Dinitz, A. V. Karzanov, M. V. Lomonosov. *"On the structure of the system of minimum edge cuts of a graph"*, Studies in Discrete Mathematics, 1976. (Théorème d'existence de la représentation cactus).
2.  **[KT86]** A. V. Karzanov, E. A. Timofeev. *"Efficient algorithms for finding all minimum edge cuts of a nonoriented graph"*, Cybernetics, 1986. (Algorithme déterministe de fusion et construction).
3.  **[KS96]** D. R. Karger, C. Stein. *"A new approach to the minimum cut problem"*, Journal of the ACM, 1996. (Contractions de Karger-Stein).
4.  **[HHS24]** Z. He, S. Huang, T. Saranurak. *"Cactus Representation of Minimum Cuts: Derandomize and Speed up"*, arXiv, 2024.
