# Analisi Esplorativa di un Catalogo Stellare (Diagramma Colore–Magnitudine)

Primo mini-progetto in Python (`pandas`, `numpy`, `matplotlib`) per esplorare dati astrometrici e fotometrici, filtrare misure di parallasse con errore relativo elevato e ricavare una stima della magnitudine assoluta.

## Metodologia
1. **Diagnostica dell'errore relativo sulla parallasse** ($\sigma_\varpi / \varpi$): analisi della distribuzione su scala lineare e logaritmica per valutare l'impatto della soglia di selezione.
2. **Filtraggio e calcolo grandezze**: esclusione di valori non finiti, parallassi non positive e misure con errore relativo superiore alla soglia impostata (`max_err_rel_plx = 0.2`), seguita dal calcolo della distanza $d\ [\text{pc}] = 1000 / \varpi\ [\text{mas}]$, della magnitudine assoluta e della propagazione lineare dell'incertezza da parallasse.
3. **Visualizzazione**: generazione del diagramma colore–magnitudine assoluta con asse delle magnitudini invertito secondo la convenzione astronomica.

## Risultati e grafici
- Diagnostica dell'errore relativo: `figures/diagnostica_err_rel_parallasse.png`
- Diagramma colore–magnitudine assoluta: `figures/diagramma_colore_magnitudine_assoluta.png`

## Limiti e sviluppi futuri
- Il dataset di prova iniziale è solo un campione dimostrativo: il prossimo passo è sostituirlo con un sottoinsieme reale (es. da Gaia Archive) e tenere conto di bias di selezione ed estinzione interstellare.

## Come eseguire
Dalla cartella principale del progetto:
```bash
python src/analisi_catalogo.py
