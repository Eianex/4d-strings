# Órdenes de los Yukawas en los modelos Z6-I sin supersimetría

Tarea `z6i-yukawa-orders`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `z6i-class.md`. **En curso.**

## 0. Reglas, escritas antes de calcular

«Orden» es el número de vevs de escalares neutros bajo el Modelo Estándar que hay que añadir a (fermión)(fermión)(Higgs). Se usan las reglas exactas: suma cero de las 14 cargas, y suma cero de los momentos derechos y H tras los cambios de *picture*. Son condiciones necesarias: los órdenes son cotas inferiores y no calculo ningún coeficiente.

| prueba | el modelo falla si |
|---|---|
| 0. Estados | mi enumeración con momento derecho no reproduce el motor exacto en los modelos guardados, o no cumple anomalías e índice en los demás |
| 1. Top | ningún doblete Higgs da Q u H a orden 0, 1 o 2 |
| 2. Una sola familia pesada | para todo Higgs que da top, la matriz up tiene rango mayor que 1 al orden del top. Fallo *duro* si ocurre a orden 0 (no depende de los vevs). Fallo *blando* si se arregla apagando vevs |
| 3. Bottom | con el mismo Higgs (conjugado), el Q del top no tiene Q d H* a ningún orden (V_tb = 0), o lo tiene a orden menor o igual que el top en todas las elecciones |
| 4. Tau | lo mismo para L e H*: tiene que existir y a orden mayor que el top |
| 5. Pares de más | algún par d, L, u, e no recibe masa a ningún orden |
| 6. Ruptura | los neutros no dejan exactamente SU(3) × SU(2) × U(1)_Y (solo cargas) |
| 7. Protón | no elimina: se informa del orden más bajo de intercambio de bosones y de escalares |

Un modelo **pasa** si cumple 0 a 6 con un mismo Higgs. «Orden infinito» quiere decir que ninguna combinación entera de cargas lo permite.

**Búsqueda (pregunta 3).** Filtros en este orden: índice 3 exacto; ningún taquión en los 12 sectores; se rompe al Modelo Estándar con Y fuera de grupos ocultos; tabla de órdenes. Un modelo es *mejor* que el tipo II si pasa más pruebas de esta tabla, o las mismas con menos pares de más. Tope: un proceso y unas 2 horas. Diré qué fracción de clases queda cubierta.
