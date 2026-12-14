# BioMarker Lab

Interface locale de recherche pour le dataset PXD008408, avec orchestration LangGraph du prétraitement, du classement des protéines, des tests statistiques et du rapport.

## Démarrer sous Windows

Double-cliquer sur `lancer_interface.bat`, ou exécuter depuis ce dossier :

```powershell
.\.venv\Scripts\python.exe -m streamlit run interface/app.py
```

Le navigateur ouvre l’interface locale. Garder le terminal ouvert ; `Ctrl+C` arrête le serveur.
Pour réinstaller les dépendances dans un environnement Python 3.11 :

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

## Fonctions

### Parcours de démonstration

1. Dans **Vue d’ensemble**, lancer l’analyse et suivre les quatre étapes jusqu’à « Analyse terminée ».
2. Dans **Protéines**, rechercher P07602. Lire les différences BTUM − BTIS patient par patient, puis comparer les médianes des profils ER/PR/HER2. Ces groupes comptent trois et cinq patients.
3. Dans **Rapport**, montrer la matrice de confusion et le tableau de stabilité de la sélection. Le rapport Markdown se télécharge depuis cette page.

### Rôle des quatre nœuds LangGraph

| Nœud | Travail effectué | Résultat transmis |
|---|---|---|
| Prétraitement | Apparier les abondances déjà quantifiées de la Table S6 aux annotations de la Table S1, agréger les répétitions et passer en log2 | Matrice de 16 tissus × 299 protéines et métadonnées |
| Sélecteur de features | Calculer les différences appariées et classer les protéines par amplitude de la médiane | Classement descriptif et différences individuelles |
| Validateur statistique | Tester les différences avec correction BH et évaluer les deux modèles scikit-learn | Tests, prédictions hors entraînement et sélections par tour |
| Rédacteur du rapport | Vérifier la cohérence des résultats et présenter les effets, les prédictions et les limites | Rapport français téléchargeable |

L’état partagé conserve le statut, les étapes terminées, leurs résultats et les erreurs. Après chaque étape intermédiaire, LangGraph consulte cet état pour continuer ou arrêter le parcours en cas d’échec. Le prétraitement commence après la quantification des spectres.

### Lecture des résultats de classification

Chaque tour réserve les deux tissus d’un même patient au test. Les sept autres patients servent à ajuster la standardisation et la régression logistique. Le modèle réduit sélectionne aussi ses cinq protéines sur ces sept patients. Les profils cliniques servent à la comparaison descriptive dans l’interface.

Les deux procédures classent correctement 14 tissus sur 16 en validation interne. P08123 figure dans les huit sélections. La composition du groupe de cinq varie selon le tour. Ces résultats concernent le classement de tissus chez huit patients atteints de cancer. L’utilité diagnostique d’un panel fixe reste à vérifier dans une cohorte indépendante.

- Vue d’ensemble : état des quatre étapes, indicateurs et graphique des résultats.
- Protéines : recherche UniProt, filtre BH, comparaison des huit paires et export CSV.
- Rapport : lecture et téléchargement du rapport Markdown et des résultats complets.
- Méthode & données : protocole, métadonnées et limites.

Le bouton « Lancer l’analyse » recalcule et remplace les fichiers de résultats en exécutant le workflow existant. Une exécution en erreur masque les résultats précédents. Ne pas lancer simultanément le workflow en ligne de commande et dans l’interface.

## Données et interprétation

Les deux classeurs existants dans `data/raw` sont nécessaires : `BTIS-BTUM.xlsx` et `data sheet 1.xlsx`. L’application est conçue pour ce dataset, sans import de classeur arbitraire.

Huit patients appariés, seize échantillons et 299 protéines. Le résultat actuel comporte 74 p-values brutes inférieures à 0,05 et aucune protéine significative après correction BH à 0,05. Les résultats restent exploratoires, sans validation diagnostique.

L’agrégation par deux médianes et la correction BH sont les choix du projet ; ils ne reproduisent pas exactement l’analyse de l’article. Les quatre modules sont orchestrés de manière déterministe, sans LLM ni décision autonome.

## Vérifier l’interface

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s tests -p "test_interface.py"
```

Les tests vérifient les pages, les filtres, les huit paires et le masquage des anciens résultats en cas d’erreur.
