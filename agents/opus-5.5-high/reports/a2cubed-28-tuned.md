# Contenido 28 con un solo número elegido: ¿hay un vacío de verdad?

Tarea `a2cubed-28-tuned`, opus-5.5-high (Fable 5.2), 25 de diciembre de 2026. IDs propuestos: R7026 a R7029. Programa: `scripts/a2cubed_28_tuned.py`. Datos: `data/a2cubed_28_tuned.json` (32 sorteos, todos los vevs y números).

# Veredicto: apartado

**Con μ como único número elegido, el contenido 28 no da un vacío bueno.** Hay vacíos reales que aguantan al subir el grado de W, y en algunos μ es pequeño y el Higgs ligero es el del top. Pero en todos ellos las fuerzas fallan por 13 o más, y no se arreglan ni eligiendo cuatro masas a mano.
Es «apartado» según el criterio escrito antes, no «descartado»: seguí ramas sin pasear por las direcciones planas, y eso no es una prueba de imposibilidad.

# 1. ¿Hay ramas que convergen? Sí

Por cada sorteo de W resolví F = D = 0 a grado 7 en los 67 campos, añadí el grado 8 con los mismos coeficientes, y luego el 9. Todo con V < 10⁻³⁰ y solo el Modelo Estándar sin romper. *Numerical.*

| inicio | sorteos | resueltos a grado 7 | hasta grado 9 | cambio 7→8 (mediana) | cambio 8→9 (mediana) | convergen | no convergen |
|---|---|---|---|---|---|---|---|
| `vacuum_degree6_24of25` | 20 | 20 | 19 | 0,17 | 0,023 | 9 | 5 |
| mi conjunto de 30 vevs | 12 | 11 | 8 | 0,25 | 0,022 | 3 | 3 |

«Cambio» es el mayor cambio de |v| en un campo. «Converge» es el criterio de abajo: baja a la mitad o más y acaba en 0,02 o menos.

* **El paso de 7 a 8 es siempre un salto** (0,12 a 0,26). No hay camino continuo: al encender el grado 8 poco a poco, la rama se corta enseguida. El vacío de grado 7 es del corte, como dijo `a2cubed-28-joint`.
* **El paso de 8 a 9 es otra cosa.** En 12 de 27 sorteos el vacío casi no se mueve, y en los mejores cambia 0,0007. La predicción escrita antes (0,25 → 0,07 → 0,02) se cumple en la mediana y se supera en esas ramas.
* **No es un efecto del corte en las ramas buenas:** en ellas hay términos de W hechos solo con campos encendidos ya a grado 8 o menos, y el vacío los resuelve.
* Grado 10: no cabe en 2,5 GB. El grado 9 ya pide 2,3 GB una sola vez; después se guarda en un fichero ligero.

# 2. Qué dan esos vacíos

**El H_u del top se pierde casi siempre.** Desde `vacuum_degree6_24of25`, el Higgs ligero es el del top en 20 de 20 vacíos a grado 7, en 8 de 20 a grado 8 y en 5 de 19 a grado 9. *Numerical.*
De las 9 ramas que convergen, solo **3** lo conservan. Desde mi conjunto de 30, ninguna de las 3.

Las tres ramas que convergen con el H_u del top, a grado 9. Medianas de 12 sorteos de masas y Yukawas:

| | sorteo 4 | sorteo 8 | sorteo 13 | mejor de `a2cubed-28-joint` (grado 8) |
|---|---|---|---|---|
| cambio 7→8, 8→9 | 0,17; 0,0007 | 0,14; 0,0007 | 0,17; 0,004 | 0,25; 0,07 (y se estropea) |
| vev mayor | 0,27 | 0,35 | 0,32 | 0,40 |
| peso del H_u del top | 0,98 | 1,00 | 1,00 | 1,00 (0,67 a grado 9) |
| μ (GeV) | 5·10⁷ | 6·10⁶ | 2·10⁷ | 8·10¹¹ |
| los 25 pares con masa | sí | sí | sí | sí |
| par más ligero (GeV) | 4·10⁷ | 10⁹ | 2·10⁶ | 10¹¹ |
| sextete; triplete débil (GeV) | 6·10⁶; 450 | 7·10⁸; 190 | 4·10⁹; 11 | sin masa hasta 8 vevs |
| up: rango, charm/top, up/top | 3; 0,003; 2·10⁻¹⁰ | 3; 0,0015; 2·10⁻¹⁰ | 3; 0,0025; 2·10⁻⁹ | 3; 10⁻³; 3·10⁻⁸ |
| bottom/top; strange/bottom | 0,0013; 0,003 | 0,9; 2·10⁻¹⁰ | 0,0015; 10⁻⁷ | 0,59; 0,6 |
| tau/bottom | 0,008 | 10⁻⁵ | 10⁻⁵ | 0,69 |
| protón dim 5: m_S necesaria (GeV) | 10¹¹ | 10¹³ | 10¹¹ | 3·10⁸ |
| protón dim 6 | pasa | falla | falla | pasa en el 33 % |
| **fuerzas, fallo en 1/α** (límite 0,5) | **17** | **13** | **14** | 6,3 |
| fallo eligiendo 1, 2, 3, 4 masas | 12; 7; 4,5; 3,3 | 9; 6,7; 4,8; 3,6 | 8; 5,7; 3,9; 2,6 | — |
| puntos 3 a 12 que pasan | 6 | 5 | 5 | 8 de 12 |

* **μ sale pequeño sin tocar nada:** de 6·10⁶ a 5·10⁷ GeV, muy por debajo del umbral de 10¹² y de lo que dan los vacíos de grado 7 (4·10¹¹). Aquí el número elegido no haría falta para μ. *Numerical, coeficientes al azar.*
* **Las fuerzas son el fallo, y es grande.** Hay pares e, d y L entre 10⁶ y 10¹¹ GeV, y un triplete débil casi sin masa. Subir a mano las cuatro masas que más ayudan (cuatro pares e, hasta 10¹⁷ GeV) deja el fallo en 2,6 a 3,7.
  Con μ como única cantidad elegida el fallo es de 13 a 17. *Numerical: un lazo con el desplazamiento de dos lazos de `a2cubed-28-joint`, error 0,4. No pasé el programa completo de dos lazos, porque el fallo es treinta veces el límite.*
* **Los sabores tampoco:** el quark up sale 10⁻⁹ veces el top, y strange y tau quedan muy por debajo de lo medido.
* El triplete débil a 11–450 GeV estaría excluido como partícula cargada ligera, salvo que la ruptura de supersimetría lo suba: abierto.

# 3. Recuento de cantidades elegidas

α_st y m_S aparte, como en todos los modelos. μ: una, aunque aquí sale sola. Para las fuerzas: **más de cuatro masas**. El criterio de «vivo» admitía cero.
El de «apartado» pedía que fallara en 4 de 5 ramas que convergen: fallan las 9 de `vacuum_degree6_24of25` (6 pierden el H_u del top, 3 fallan las fuerzas) y las 3 de mi conjunto.

# Qué se ha calculado y qué se supone

* **Calculado:** F = D = 0 en los 67 campos pares con todos los términos de W hasta grado 9, V < 10⁻³⁰; masas, Yukawas, protón y fuerzas con los programas de `a2cubed-28-joint`.
* **Supuesto:** coeficientes de orden 1 al azar, cúbicos exactos; potencial de Kähler canónico; unidad 1/√α′ = 1,36·10¹⁸ GeV.
* **Sin hacer:** el paseo por las direcciones planas (unas 40 a 50 por vacío). Lo intenté 8 minutos en una rama con V < 10⁻³⁰ y no mejoró. `a2cubed-28-joint` vio que el paseo sube la nota, así que **puede haber puntos mejores en la misma rama**.
  Tampoco grado 10, campos impares ni el programa completo de dos lazos.
* **Aviso sobre la memoria:** el grado 9 se construye una vez con 2,3 GB, justo bajo el límite.
* **Comprobación:** ruff en el programa nuevo. Ni pytest ni Lean.

# Títulos propuestos para el registro

* R7026 (numerical): Content 28: F = D = 0 vacua followed from degree 8 to degree 9 of W move by 0.023 in the median and by 0.0007 on the best branches; from degree 7 to 8 they always jump by more than 0.1.
* R7027 (numerical): Content 28: the light H_u is the top's in 20 of 20 degree-7 vacua from vacuum_degree6_24of25, in 8 of 20 at degree 8 and in 5 of 19 at degree 9.
* R7028 (numerical): Content 28: on the three converging branches that keep the top's H_u, mu is 6e6 to 5e7 GeV and all 25 pairs are massive, but the forces miss by 13 to 17.
* R7029 (numerical): Content 28: choosing four pair masses by hand still leaves the forces missing by 2.6 to 3.7 on those branches.

# Siguiente paso exacto

Si se quiere reabrir: pasear dentro de las ramas de los sorteos 4, 8 y 13 a grado 9, con el fallo de las fuerzas como única nota, y ver si baja de 3 sin perder el H_u del top. Si no baja, el 28 pasa de apartado a descartado con un número elegido.

**Línea para el mapa:** contenido 28 (A2³, paridad de materia) — apartado — con μ como único número elegido hay vacíos que convergen en el grado de W, pero las fuerzas fallan por 13 a 17 y no se arreglan con cuatro masas elegidas.

---

# Criterios, escritos antes de calcular

**Pregunta.** Se renuncia a prohibir μ del todo (`a2cubed-28-cone`: imposible por cargas). Se acepta **un** número elegido a mano, μ o la masa del Higgs. ¿Hay entonces un vacío real del contenido 28 en el que lo demás salga solo?

**Palabras.** «Vev»: valor de un campo en el vacío, en unidades de 1/√α′ = 1,36·10¹⁸ GeV (g_st = 1,12). «Grado K»: W cortado en los términos de grado ≤ K. V = Σ|F|² + ΣD²/2. «Sorteo de W»: los coeficientes desconocidos al azar, los cúbicos exactos.

**Inicios.** (a) `vacuum_degree6_24of25` (el `V24` de `a2cubed-28-joint`). (b) Mi conjunto de 30 vevs de `a2cubed-28-cone`. Los 67 campos pares quedan libres.

**Continuación en el grado.** Por cada sorteo: se resuelve a grado 7; se añaden los términos de grado 8 **sin cambiar los coeficientes de antes**, y se resuelve desde el mismo punto; lo mismo a 9, y a 10 si cabe en 2,5 GB. Sin paseo entre medias.
Cinco sorteos de W por inicio como mínimo. Programas: los de `a2cubed-28-joint` (@ model a8e802a4) y la continuación de `a2cubed-alist-walk` @ abf3daaa.

**Vacío resuelto:** V < 10⁻³⁰, solo queda el Modelo Estándar (rango de cargas 11) y D = 0 con todos los generadores ocultos. Se da el vev mayor; |v| ≤ 0,3 pasa, hasta 0,4 «casi».

**Desplazamiento** de K a K + 1: el mayor cambio de |v| en un campo. Se da también el grado del primer término de W hecho solo con campos encendidos (|v| > 10⁻⁶): si es K + 1, el vacío es del corte.
**Una rama converge** si el desplazamiento baja al menos a la mitad en cada grado y el último es ≤ 0,02. **No converge** si el último es > 0,05 o crece. Entre medias: «dudoso».
Predicción escrita antes: si la serie en vevs de tamaño v ≈ 0,3 converge, los desplazamientos deben caer como v por grado, es decir 0,25 → 0,07 → 0,02. Si no caen, el corte no sirve a estos vevs.

**En cada vacío resuelto**, medianas de 12 sorteos de masas y Yukawas, con los umbrales de `a2cubed-28-joint` sin cambios:
peso del H_u del top en el H_u ligero (≥ 0,9 pasa, ≥ 0,3 casi); μ en GeV; los 25 pares con masa; rangos y cocientes de up, down y leptones; protón de dimensión 5 (m_S necesaria) y 6; fuerzas (fallo en 1/α, ≤ 0,5 pasa).

**Recuento de cantidades elegidas**, como en `local-lr-check`: cuenta toda cantidad que se varía para casar. α_st y m_S se dan aparte, porque las tienen todos los modelos. μ cuenta **una**. Cada masa que haya que mover a mano más de un factor 3 de su valor en el vacío cuenta una.
Para las fuerzas se da el fallo sin mover nada y el número mínimo de masas que hay que mover para bajar de 0,5.

**Veredicto.**
* **vivo:** hay una rama que converge, con H_u del top (peso ≥ 0,9), los 25 pares, rango 3, protón que pasa con m_S ≤ 10¹² GeV, y fuerzas ≤ 0,5 con μ como única cantidad elegida, en al menos 3 de 5 sorteos de W.
* **apartado:** hay rama que converge, pero en ella se pierde el H_u del top o un rango, o las fuerzas piden dos masas elegidas o más además de μ, en al menos 4 de 5 sorteos.
* **abierto:** ninguna rama converge hasta el grado alcanzado, o los sorteos discrepan.

**Comparación.** Una tabla contra el mejor vacío de `a2cubed-28-joint` (grado 8: ocho puntos de doce, fuerzas 6,3).

**No se repite** `local-tuned-higgs` (27, 37, B8CDD4279DA2, solo conjuntos publicados). «No encontrado» no es «imposible».
