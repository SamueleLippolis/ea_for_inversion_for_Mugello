## Overview 
Ti chiedero delle piccole correzioni al prompt di prima e delle funzionalità per creare plot dei risultati.

## Piccola correzzione alle cose di prima
Decimali di tempo e metriche di diversità:
Vorrei modificassi il modo in cui l'elapsed time e la diversity viene riportata nel report. Vale sia per il risultato finale dell'esperimento ma anche quelli in history.
Vorrei i decimali salvati del tempo fossero solo 2, mentre vorrei che i decimali della diversità fossero solo 4. Nel caso NGA vorrei la intra e e inter diversity siano anche quelle salvate con solo 4 decimali. 

Posizionamento nel report NGA:
Attualmente nel report NGA, in history le metriche sono slavate con il segeunte ordine: pop_diveristy, inter, time, intra. Vorrei l'ordina fosse invece pop_diversity, inter, intra, time.

Aggiungere la diversità finale in ogni algoritmo:
Nel report di ognun odei tre algoritmi, nella parte dei risultati complessivi dopo run, residual e distinct_high_quality_solutions tu inserissi anche la diversità all'ultima generazione riportata.

## Descrizione grafici
**1. Algorithm dynamics plot**

Questo algoritmo è valido per ogni diverso algoritmo, ma descrive un singolo algoritmo durante un esperimento. Forse dopo sono ambiguo ma specifico qui non voglio che ci siano i risultati dei tre algoritmi qui. 

Create a single figure composed of three line plots, each having the cumulative number of fitness evaluations on the X-axis and a different metric on the Y-axis:

- Best fitness so far.
- Population diversity.
- Elapsed time (seconds).

Each subplot should contain one curve per algorithm (GA, NGA, PSO), maintaining consistent colors across subplots and a single legend for the entire figure.

The layout should be customizable through a `layout` parameter:
- `vertical`: three vertically stacked subplots (3 × 1), sharing the X-axis and having independent Y-axes.
- `horizontal`: three side-by-side subplots (1 × 3), with the same X-axis scale and independent Y-axes.

**2. NGA diversity dynamics plot**

Create a single line plot, specific to NGA, with the cumulative number of fitness evaluations on the X-axis and three curves on the same Y-axis:

- Population diversity.
- Mean intra-deme diversity, weighted by deme size.
- Inter-deme diversity.

The three metrics can share the same Y-axis since they represent distances in the normalized parameter space. The purpose is to visualize how global diversity, within-deme diversity, and between-deme diversity evolve throughout the optimization process.

## Posizionamento
Config:
Vorrei in congigs/ creassi un config chimato "plot" in cui ci sono solo due valori uno è "generate_plot" che puù essere true or false. L'altro è "orientation_plot" che puù essere vertical o horyzontal. 

Vorrei i file per i plot siano in src. 

Vorrei ogni scripts usi questa funziona di plot per plottare il/i grafici conseguente al run dell'algoritmo (solo se da confif plot = True). E che il tipo di "Algorithm dynamics plot" dipenda dal parametro del config se è horyzontal o vertical. 

I plot devo essere nel folder del loro esperimento allo stesso livello ad esempio di report, non aggiungerei ulteriori annidamenti di cartelle
