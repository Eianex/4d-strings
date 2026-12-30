# core-review4, paso 1: cota propia, escrita antes de leer core-lumps

Unidades ħ = c = 1, l = 1 (longitud de la cuerda). d = D − 1 direcciones de espacio. Cargas ±1, q copias
de cada signo, exclusión de Pauli dentro de cada copia, energía cinética T(p) = √(p² + m²) − m, energía
de un par ±a/r^(d−2) para r ≥ 1 (carga repartida en una esfera de diámetro 1). u(r) = 1/max(r,1)².
Se pide E ≥ 0 con la masa ya restada: eso es "no hay cuerpo ligado". Usar T ≥ |p| − m sólo daría E ≥ −N m.

1. **Electricidad.** Se reparte cada carga en una esfera de radio máx(δ,1)/2, con δ la distancia a la carga
   contraria más cercana. Esferas contrarias no se cortan; entre iguales, repartir sólo baja la repulsión;
   la energía total de cargas repartidas es ≥ 0. Queda V ≥ −2^(d−3) a Σ 1/max(δ,1)^(d−2) ≥ −2^(d−3) a Σ u(δ).
   En D = 5: V ≥ −2a Σ u(δ). No usa la exclusión.
2. **Piezas rápidas.** Se corta en el momento Λ. Arriba T ≥ Λ²/(Λ+2m); abajo T ≥ p²/(Λ+2m). Como u ≤ 1, el
   término cruzado se paga con la parte rápida: T − g u ≥ [p² − G u]/(Λ+2m), con H = Λ²/(Λ+2m) y
   G = (Λ+2m) g H/(H − g). Con m = 0 y Λ = 2g sale G = 4g²: el acoplo efectivo es cuadrático.
3. **Un signo en el campo del otro, fijo.** En la bola de radio D_j (mitad de la distancia al vecino) alrededor
   de cada centro: Hardy con f = r^(−s) + (s/2) r², que tiene derivada nula en el borde. El resto, ~2G/D_j²,
   se paga con Lieb-Thirring (constante 1,456 × la clásica, Frank, Hundertmark, Jex y Nam; citada de
   memoria, no abierta aquí). Sale Σ_rojas T ≥ g Σ_rojas u(roja-azul) − C(g) Σ_azules u(azul-azul), C ~ G^(1+d/2).
4. **Exclusión.** Coloreando al azar en dos colores las piezas de una copia: T ≥ (g/2 − C) Σ u(vecina igual) = κ Σ u.
5. **Suma.** Una fracción η de la cinética paga C; el resto paga la atracción. Con q copias se promedia sobre las
   copias contrarias (pérdida lineal en q, no óptima). Queda **a·q ≤ g κ/(κ + C)/2^(d−3)**.

| D | m l = 0 | 0,01 | 0,1 |
|---|---|---|---|
| 5 | a·q ≤ 0,0985 | 0,0951 | 0,0748 |
| 6 | 0,0815 | 0,0796 | 0,0672 |
| 7 | 0,0578 | 0,0568 | 0,0498 |
| 8 | 0,0377 | 0,0371 | 0,0334 |
| 9 | 0,0233 | 0,0230 | 0,0210 |
| 10 | 0,0139 | 0,0138 | 0,0127 |

**Resultado del paso 1.** D = 5, a = 1/25: E ≥ 0 para todo N con q = 1 y q = 2 copias por signo; con más copias
esta cadena no lo demuestra. D = 6: q ≤ 2. D = 7: q = 1. D = 8 a 10: esta cadena no llega a 1/25.

**Dónde es falso.** Sin exclusión (bosones cargados ligeros) y con la fuerza suavizada, la energía de
fluctuación por pieza es negativa a cualquier densidad y no la frena el número: con a = 1/25 vale −0,0054/l a una pieza
por volumen de cuerda. Confinar cuesta ~1/R por pieza, así que un cuerpo de R de unos cientos de l,
con densidad de cuerda, sí se liga en este modelo (argumento físico, no demostración). Con Fermi, el mismo cálculo exige del
orden de 10^10 copias. Por tanto "por muchas que sean" necesita "que se excluyan" y un q acotado.

**Convenio:** aquí un par vale a ÷ r^(d−2); core-lumps escribe (a/n) ÷ rⁿ, así que mis números se multiplican por n = D − 3 para comparar (nota añadida después de leer).

Números: `scripts/core_review4.py` (optimización en doble precisión, sin aritmética de intervalos).
