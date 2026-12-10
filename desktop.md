Vorrei fare un refacturing del codice. 
Di seguito ti lascio:
- idea generale
- richiesta specifica: richieste esplicite divise per ogni folder 
- cosa non fare 

## Idea generale:
- utilizzare il codice, quindi gli algoritmi e la logica già definita 
- strutturare in modo gerarchico e più semplice la repo seguendo le linee ti darò

## Richiesta specifica
### configs/
Qui vorrei non avessi folder interni come "colline_pisane" e "whittier_narrow". 
Vorrei che da i json interni a "colline_pisane" e "whittier_narrow" tu estraessi informazioni per creare i seguenti json direttamente dentro configs/:
- ga: configura ga (va bene per qualsiasi dataset a cui venga applicato)
- nga: configura nga (va bene per qualsiasi dataset a cui venga applicato)
- pso: configura pso (va bene per qualsiasi dataset a cui venga applicato)
- colline_bounds: gli intervalli dello spazio di ricerca per colline pisane (che attualmente sono scritti dentro la configurazione di configs/colline_pisane/ga_nga.json e configs/colline_pisane/pso.json)
- whittier_bounds: gli intervalli dello spazio di ricerca per whittier (che attualmente sono scritti dentro la configurazione di configs/whittier_narrow/ga_nga.json e configs/whittier_narrow/pso.json)

### scripts/
- run_ga_nga vorrei lo separi creando due diversi run_ga e run_nga per i due rispettivi algoritmi
- per quanto riguarda run_pso e i due nuovi run_ga e run_nga vorrei possano essere chiamati come 'python3 run_nga --config/colline_bounds'. Quindi, run_nga sa che di default deve prendere configs/nga siccome lì hai i parametri di nga, ma poi da terminal gli puoi specificare su quale dataset vuoi lavorare (per selezionare dataset e bounds) usando --config/colline_bounds. Vorrei che se non viene specificato nulla, allora i bounds scelti da config e il dataset scelto dai dati siano quelli di Whittier_Narrow. 

### src/
- inversion.py ha sia funzioni utili a tutti gli algoritmi di inversione, sia funzioni specifiche di ga e nga: vorrei che separi creando tre file: inversion.py (che è comune a tutti in quanto riguarda l'inversione), ga (solo per ga), nga (solo per nga). Ricordo che abbiamo già pso in src, quindi li non serve toccare secondo me. 

### results/
- vorrei creassi due folder interni: "colline" e "whittier". Dentro ciascun folder vorrei ci siano 3 folder: "pso", "ga", "nga" (il motivo è che, ad esempio, vorrei fare piu run di pso per whittier quindi voglio salvare i risultati di ognuno nel folder reports/whittier/pso)
- Vorrei che nel singolo esperimento, ad esempio pso per whittier, vengano salvati anche il config di pso e quello di whittier_bounds in modo tale da avere i parametri del modello di inversione e avere i bounds di ricerca specifici. Vorrei inoltre che se dovessi lanciare due volte un algoritmo, diciamo pso, per lo stesso dataest, diciamo whittier, vorrei non sovrascrivesse il file in reports. Quindi, potresti aggiungere un meccanismo di salvataggio del nome che includa nel nome anche una data o un codice univoco, ad esempio 167267816_pso andrebbe bene.
 


## Cosa non fare 
Quando di dico che cosa vorrei nel folder, non vuol dire che devi rimuovere o spostare il resto. Rimuovi cose solo se l'ho esplicitato.
