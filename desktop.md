## Premessa:
- nei file, se non è specificato vuol dire i risultati sono stati ottenuti lanciano l'algoritmo con i bounds del paper. Se è specificat fParam vuol dire abbiamo applicato i bounds di Franco
- Vorrei la risposta mi dai sia completa ma sintetica

## Task 1
Prenendo tutte le soluzioni di tutte le run aventi dei residui <= 62, ti chiedo:
- Per ogni variabile definire l'interevallo delle possibili soluzioni, quindi per ogni variabile dire se è restringibile oppure non è chiaro se c'è un esplicita convergenza verso una regione. 
- Vorrei provi a vedere se ci sono dei cluster di soluzioni, cioè che in tutte le variabili si parlano (ad esempio avendo una differenza relativa bassa per ogni)

## Task 2
Vorrei prendi la versione di GA, NGA e quella PSO pop36 usata con bounds di franco (fParam) e 
- controlli se le soluzioni, variabile per variabile, utilizzando gli allargamenti che abbiamo abbiamo applicato con franco_bounds invece che quelle del paper
- viceversa, ovvero se la soluzione del paper oppure quella di GA con bounds del paper, hanno delle variabili di soluzione che non sarebbe stato possibile ottenere usando i bounds di Franco.

## Task 3
Date le considerazioni ottenute, vorrei mi proponi un intervallo di ricerca, il più stretto ma sensato possibile, prenendo in considerazioni le soluzioni top ottenuti con i bounds del paper e con i bounds di franco 