---
# Analisi CFD e Post-Processing di un Getto Swirl

Questo repository contiene l'architettura software e la pipeline di analisi dati sviluppata come contributo ingegneristico principale per la mia tesi di Laurea Triennale in Ingegneria Aerospaziale presso l'"Università degli Studi di Napoli Federico II".

## Titolarità e Scopo
Il progetto si concentra esclusivamente sull'automazione dell'estrazione dati e sull'analisi fisico-matematica di simulazioni fluidodinamiche multifase. 
* **Il mio contributo:** Sviluppo degli script di estrazione in Python (ParaView), progettazione degli algoritmi MATLAB per il calcolo cinematico, filtraggio morfologico (voxelizzazione 3D) e calcolo delle metriche di atomizzazione (Sauter Mean Diameter, Swirl Numbers, Breakup Length).
* **Risorse Esterne:** La simulazione numerica originale, la mesh e le equazioni del solutore Basilisk non sono di mia proprietà e non sono incluse in questo repository.

## Competenze Tecniche Dimostrate
* **Data Engineering:** Gestione e riduzione dimensionale di griglie AMR (Adaptive Mesh Refinement) massive tramite pipeline automatizzate.
* **Sviluppo Scientifico:** Vettorializzazione di calcoli complessi in MATLAB, inclusa l'identificazione di cluster di fluidi tramite teoria dei grafi e l'estrazione di profili di velocità.
* **Fluidodinamica Avanzata:** Identificazione del vortex breakdown tramite flussi di momento e isolamento di gocce stabili da legamenti transienti tramite l'analisi dei tensori d'inerzia 3D.

Per la documentazione tecnica completa, la metodologia matematica e le istruzioni di utilizzo del codice, si prega di fare riferimento al [README in lingua inglese](README.md).
