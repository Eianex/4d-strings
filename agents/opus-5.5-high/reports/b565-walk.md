# B565D9970A05: techo, conjuntos y paseo por vacíos

> **Nota de la integración 26 (27 de diciembre de 2026).** Los puntos guardados de la clase 23 son ceros solo del W calculado con la regla vieja del espín oculto. Astra lo ha medido en la semilla 1: faltan 74 monomios hasta grado 8 y V sube a 1,05·10⁻¹⁰ al ponerlos.

`opus-5.5-high`, tarea b565-walk, 25 de diciembre de 2026 (empezada con Opus 5.6, terminada con Fable 5.2). IDs propuestos R7250 a R7255. Un solo código, nadie más lo ha comprobado. Los criterios, escritos y subidos antes de calcular (3e36b62a), están al final sin cambios.

## Resultado

**Abierto, y más débil que antes: hay vacíos resueltos con todos los pares extra con masa, pero en ninguno sale el quark top.** *Numerical, búsqueda; «no encontrado» no es «imposible».*

1. **El techo lo pasan 25 de 35 clases** (116 de 142 caracteres). Con todos los campos pares encendidos y hasta seis vevs: ningún par sin masa, el H_u del top cúbico puede quedar ligero y las tres Yukawas llegan a rango 3.
2. **Cinco vacíos resueltos a grado 8** (V de 4·10⁻³⁴ a 2·10⁻³¹, los 14 U(1) y los 16 generadores ocultos rotos, el vector con hipercarga con masa), en las dos clases mejores (23 y 24). Lo nuevo frente a R7208: **dos de ellos dan masa a todos los pares**, los d incluidos (d más ligero 10¹³ y 10⁷ GeV), y al octete y al triplete débil (10¹⁰ y 3·10⁷ GeV).
3. **El top falla en los cinco.** La Yukawa mayor del tipo up nunca pasa de 0,002 (hace falta cerca de 0,8). Ocurre de dos maneras:
   - el H_u ligero es el del top (peso 0,99 a 1), pero el Q del acoplo cúbico es justo el que se empareja con el Q̄ extra y se hace pesado (tres vacíos; peso del Q pesado en el del top: 1,00);
   - el Q del top queda ligero, pero el H_u ligero no es el del top (peso menor que 10⁻⁷; dos vacíos).
4. **Un Higgs afinado con un solo número no lo arregla.** La fila del H_u del top tiene entradas con cuatro H_d, así que un número no la anula: en el mejor vacío el H_u afinado tiene peso 7·10⁻⁷ en el del top y el factor necesario es 0,002, fuera del intervalo de 1/3 a 3.
5. **Fuerzas:** con las masas calculadas el fallo en 1/α va de 1,3 a 5,5 (límite 0,5; «casi» 1,5 en dos vacíos). Eligiendo a mano el octete y el triplete débil baja a 0,09–0,15 en cuatro de cinco: son dos cantidades elegidas, como ya decía el filtro de `a2cubed-filters-91`.
6. **Estabilidad al añadir el grado 9:** tres vacíos se mueven 10⁻⁵ a 10⁻⁴ (estables), uno 0,03 y el mejor 0,17 a 0,23. El mejor es, por tanto, el menos fiable, aunque su primer término de W hecho con los vevs es de grado 5, no del corte.

Con el criterio escrito: no es *vivo* (ningún vacío sin fallos) ni *apartado* (el techo pasa y hay vacíos con todo pesado). Queda **abierto**, con un obstáculo nuevo y concreto: el Q del top contra el H_u del top.

## Tabla frente al contenido 28

Medianas de doce sorteos de masas que el paseo no vio. ✔ pasa, ~ casi, ✘ falla. Masas en GeV con 1/√α′ = 1,36·10¹⁸ GeV. «23/1» es clase 23, semilla 1 de W.

| punto | contenido 28, mejor (grado 8) | B565, 23/1 | B565, 24/1 | B565, 23/2 | B565, 23/3 | B565, 24/2 |
|---|---|---|---|---|---|---|
| 1. F = 0 | ✔ hasta 8; del corte | ✔ hasta 8; a grado 9 se mueve 0,2 | ✔ hasta 8; se mueve 0,03 | ✔ estable (10⁻⁵) | ✔ estable (10⁻⁴) | ✔ estable (10⁻⁴) |
| 2. μ | ~ 8·10¹¹ | ✔ 8·10⁹ (75 %) | ✔ 1,4·10⁷ | ✔ 1,5·10⁷ | ✔ 10⁵ | ✔ 10³ |
| 3. peso del H_u del top | ✔ 1,00 | ✘ 10⁻¹² | ✔ 0,99 | ✔ 1,0 (75 %) | ✘ 0,008 | ✘ 10⁻⁸ |
| 4. color | ✔ | ✔ octete 9·10⁹, d 10¹³ | ✔ octete 3·10⁷, d 10⁷ | ✘ octete sin masa | ✘ octete y d | ✘ octete |
| 5. pares e | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ |
| 6. L y triplete débil | ✔ | ✔ | ✔ | ✘ triplete | ✘ | ✘ triplete |
| 7. fuerzas | ✘ 6,3 | ~ 1,3 | ✘ 1,8 | ✘ 3,3 | ✘ 5,5 | ~ 1,4 |
| 7b. con octete y triplete elegidos | – | 0,15 | 0,13 | 0,12 | 1,9 | 0,09 |
| 8. protón dim 5, m_S necesaria | ✔ 3·10⁸ | ✔ 4·10⁷ | ✔ 10³ | ✔ | ✔ | ✔ |
| 9. protón dim 6 | ~ 33 % | ✔ | ✔ | ✔ 92 % | ✘ | ✘ |
| 10. up | ✔ (up/top 3·10⁻⁸) | ✔ jerarquía, pero **y_t = 0,002** | ✘ y_t = 5·10⁻⁸ | ✘ y_t = 10⁻⁷ | ✘ | ✔ razones, y_t = 10⁻⁴ |
| 11. bottom/top | ~ 0,59 | ~ 0,09 (50 %) | ~ 0,41 | ~ | ~ | ✘ |
| 12. tau/bottom | ✔ 0,69 | ~ 0,07 (33 %) | ✔ 9,3 (58 %) | ~ | ~ 0,98 | ✔ 1,0 |
| 13. neutrino más pesado | no medido | ✔ 0,21 eV (75 %) | ✘ 2 N sin masa, Dirac 4·10⁴ eV | ✘ | ✘ | ~ |
| y_t (hace falta ~0,8) | 0,8 | 0,002 | 5·10⁻⁸ | 10⁻⁷ | 7·10⁻⁵ | 10⁻⁴ |

- Los puntos 10 a 12 comparan cocientes con la Yukawa up mayor. Con y_t tan pequeña, «pasa» ahí no significa nada físico: lo digo para que la tabla no engañe.
- 23/1 pasa o roza todo salvo el punto 3: sería «casi» si el top existiera. No existe, así que no lo cuento como «casi».
- En el contenido 28 el top sí sale (peso 1,00, y_t ≈ 0,8) y fallan las fuerzas por 6,3. Aquí las fuerzas quedan más cerca (1,3) y falla el top. Ninguno de los dos pasa.

## Qué se calculó

1. **Clases** (`b565_classes.py`, `data/b565_classes.json`). 184 paridades de materia; 142 son planas con el top cúbico (el informe anterior daba 139: la diferencia son tres caracteres que aquí pasan D = 0 con varias componentes por multiplete; no la he seguido más).
   Agrupadas por reflexiones de las raíces ocultas neutras dan 35 órbitas, todas con números distintos: 35 clases. El único H_u con acoplo cúbico Q u H_u es el del multiplete 33, de rango 1.
2. **Techo** (`b565_ceiling.py`, `data/b565_ceiling.json`), hasta seis vevs. Caen 10 clases (26 caracteres): 5 por Yukawas down o de leptones de rango menor que 3, y 5 porque falta un par (Q, d, L, octete o triplete) o el H_u del top no puede quedar ligero. En las 25 que pasan, μ está permitido con 3 vevs (17 clases), 4 (7) o 5 (1): el H_u del top no está protegido en ninguna.
   L H_u N no aparece con 0 ni 1 vev; sí con 2 (de 2 a 8 entradas).
3. **Condición fuerte de F** (`b565_weights.py`). Los términos de W tienen un peso racional común (dW = 0 obliga a W = 0) hasta grado 5 en las clases 23 a 26, hasta 6 o 7 en la mayoría y hasta 8 en ocho clases.
   En las clases 23 y 24, con W a grado 6 o más, no hay peso común: F = 0 con W ≠ 0 no queda excluido, y de hecho los vacíos hallados tienen términos de W encendidos (de 16 a 328, desde grado 3 o 5).
4. **Conjuntos** (`b565_sets.py`, programa entero; `b565_anneal.py`, recocido). El programa entero con F término a término o con la condición fuerte no cerró en 100 s: no da cota. El recocido en la clase 23 encontró 1179 conjuntos con D = 0, sin términos de W encendidos hasta grado 6, sin ecuaciones F de un solo término y con todos los emparejamientos de masas y Yukawas completos (los 40 mejores en `data/b565_sets_class23.jsonl`).
   **Esos conjuntos no sobreviven a F = 0 de verdad:** al resolver sobre el propio conjunto, de 4 a 13 de sus campos van a cero y el octete pierde su masa (seis de seis probados). La condición fuerte tampoco basta, igual que la débil en `triality-old`.
5. **Vacíos** (`b565_walk.py`, `data/b565_vacua.json`). F = D = 0 en todos los campos pares, W hasta grado 8, D con Fayet-Iliopoulos, los 14 U(1) y el generador oculto no abeliano que actúa; subida de grado en grado; V < 10⁻³⁰ con los vevs menores que 10⁻⁹ puestos a cero.
   El generador con hipercarga solo une campos neutros con campos e: su término D es cero mientras los e no tengan vev, y se exige que su vector pese (0,14 a 0,30 en cuatro vacíos, 0,003 en 24/2). El par e que se come se quita de la matriz de masas.
   Tres sorteos de W en la clase 23 y dos en la 24; 150 s de arranques y 330 s de paseo cada uno. De 151 arranques resueltos con todos los U(1) rotos, **uno** tenía todos los pares con masa; los demás dejan sin masa el octete y el triplete débil, y casi siempre uno a tres d. El paseo es el que encuentra los dos vacíos con todo pesado.
6. **Protón** (`a2cubed_28_qqql.py` sin cambios): QQQL y uude directos hasta 5 vevs y por intercambio de los cuatro tripletes pares. **Neutrinos:** Majorana, con los 57 campos impares como N (masas N N y L H_u N hasta 6 vevs), quitando los N que se comen los vectores ocultos impares.
7. **Grado 9:** cada vacío se vuelve a resolver con los términos de grado 9 sorteados dos veces. En 24/1, 24/2 y una vez en 23/1 la solución se queda en V de 2 a 9·10⁻²⁶: no cuenta como resuelta, solo el desplazamiento.

## Estado de cada afirmación

- Techo y clases: *numerical* (reglas exactas del repositorio, rangos genéricos), hasta seis vevs, una torsión.
- Pesos comunes de W: *symbolic* (fracciones exactas) sobre la lista de términos del mismo programa.
- Vacíos, masas, fuerzas, protón, neutrinos: *numerical*, coeficientes sorteados de módulo 0,5 a 1,5 (los cúbicos con su módulo exacto).
- «El top falla»: *numerical*, cinco vacíos de dos clases. La causa (el Q del top es el que se empareja con Q̄) está medida, no demostrada para todo vacío: es una *conjecture* que haya un choque general.

## Límites

- Solo 2 de las 25 clases que pasan el techo, y 5 sorteos en total (el criterio pedía cinco por paseo final; el tiempo se cortó a mitad de tarea). Las clases 25, 26, 21, 29 y 30 tienen techos parecidos y no se han andado.
- Paseos cortos (8 minutos por sorteo). El coste premiaba poco al top frente a las masas: un paseo que exija y_t ≥ 0,4 desde el principio no se ha hecho.
- Fuerzas a un lazo con el desplazamiento medio de dos lazos, sin umbrales de cuerda. Las masas y Yukawas no llevan impuestas las relaciones no abelianas ocultas (solo W entre campos neutros).
- Yukawas e intercambio de tripletes hasta 6 vevs, masas hasta 7, W hasta 8 (9 solo para la estabilidad). Una torsión. Sin segundo código.
- El programa entero no cerró: no hay ninguna cota demostrada en esta tarea.
- Comprobado: `ruff` en los archivos nuevos. No se ha lanzado pytest ni Lean.

## Títulos propuestos para el registro (solo propuestas)

- **R7250** (numerical): *B565D9970A05 has 142 D-flat matter parities with the cubic top in 35 classes; 25 classes pass the ceiling test up to six vevs (no massless pair, light top H_u possible, rank-3 Yukawas).*
- **R7251** (numerical): *In all 25 surviving classes of B565D9970A05 the mu term of the top H_u is allowed with three to five vevs.*
- **R7252** (numerical): *B565D9970A05 has F = D = 0 vacua to degree 8 (V < 1e-30, all hidden generators broken) in which every extra pair is massive, octet and weak triplet included (2 of 5 walked vacua).*
- **R7253** (numerical, search): *In the five walked vacua of B565D9970A05 the largest up Yukawa is at most 0.002: either the Q of the cubic top pairs with the extra Qbar or the light H_u is not the one of the top.*
- **R7254** (numerical): *Sets of B565D9970A05 that pass the strong F condition to degree 6 with all mass matchings complete lose 4 to 13 fields and the octet mass when F = 0 is solved on them.*
- **R7255** (numerical): *One tuned entry does not make the top H_u light in B565D9970A05: its mu row has entries with four H_d.*

R7256 a R7259 quedan sin usar.

## Siguiente paso exacto

Una pregunta barata decide si merece más tiempo: **¿puede el Q̄ extra emparejarse con un Q que no sea el del top (multiplete 64) mientras el H_u 33 queda ligero, con F = 0 resuelta?** Con `b565_walk.py walk` y un coste que exija y_t ≥ 0,4 (peso del top y Q del top ligero a la vez), 20 minutos por clase en las clases 23, 24, 25 y 26.
Si en ninguna sale, apartar el contenido; si sale, repetir la tabla con cinco sorteos y el paso a grado 9.

## Cómo repetirlo

`PYTHONPATH=src:agents/opus-5.5-high/scripts`, desde `agents/opus-5.5-high/scripts`:

```
b565_classes.py B565D9970A05 CLASSES.json            (25 s)
b565_ceiling.py CLASSES.json CEILING.json 6          (30 s)
b565_weights.py CLASSES.json                         (1 min)
b565_walk.py table CLASSES.json 23 T23.pkl 9 7 6 5 6 (90 s; la clase 24, 4 min)
b565_anneal.py T23.pkl SETS.jsonl 80 1 6 0
b565_walk.py walk T23.pkl SEMILLA 480 VACUA.json 8 150 SETS.jsonl
b565_walk.py again T23.pkl VACUA.json "NOMBRE" 9 2   (tabla, columna afinada y grado 9)
```

---

# Criterios, escritos antes de calcular

**Leído antes de escribirlos.** `a2cubed-filters-91` (R7208: siete caracteres andados, siempre tres o más d ligeros; techo a |v| = 0,2 sin pares sin masa), `local-wide-tests` (R6893), `a2cubed-28-joint`, `a2cubed-alist-walk`, `a2cubed-b8-walk` y `local-triality-old` (R7340 a R7344).

**Entrada.** B565D9970A05 con su única torsión publicada. Paridad de materia: carácter de orden 2 con W neutro, igual en las tres familias. Unidad de los vevs 1/√α′ = 1,22·10¹⁸ GeV · g_st, g_st = 1,12.

**1. Techo.** Los 139 caracteres se agrupan en clases por: número de campos pares, número de términos de W por grado (3 a 6) y paridades de todos los multipletes salvo permutación por las reflexiones de las raíces ocultas (si no se puede decidir la equivalencia, cuentan como clases distintas).
Todos los singletes pares encendidos, varias componentes por multiplete, todas las reglas exactas, hasta seis vevs, coeficientes genéricos. Una clase **cae** si
(a) algún par extra queda sin masa (quitando el que se come el vector de tipo e); (b) ningún H_u con acoplo cúbico Q u H_u de rango 1 puede quedar ligero con todos los demás pares masivos; o (c) alguna Yukawa ligera (up con ese H_u; down y leptones con H_d genérico) no llega a rango 3.
«Cae» vale hasta seis vevs. El orden de μ con todo encendido se da, no elimina.

**2. Conjuntos.** Solo en las clases que pasan. Programa entero con W hasta grado 8 (o el que quepa en 2,5 GB, y se dice), D = 0 de Cartan con el término de Fayet-Iliopoulos, todo U(1) roto, H_u del top fuera del emparejamiento de masas, y:
- F débil: ninguna ecuación F de un campo par, encendido o apagado, con un solo término encendido;
- **F fuerte** (`triality-old`): además, o ningún término de W tiene todos sus campos encendidos, o no existe un peso racional común igual a 1 en todos los términos encendidos (si existe, dW = 0 obliga a W = 0, que con coeficientes genéricos es imposible).
Un conjunto que falla F fuerte no se anda como tal: solo sirve de punto de partida si al encender el resto de campos la cumple.

**3. Paseo.** F = D = 0 en **todos** los campos pares. D con **todos** los generadores de la carga neutra y los que llevan hipercarga; estos últimos solo pueden conectar campos neutros con campos e, así que su D se comprueba y además se exige que el vector pese.
Resuelto solo con **V < 10⁻³⁰**; un vev menor que 10⁻⁹ se pone a cero y el punto debe seguir resuelto. |v| ≤ 0,3 («casi» 0,4). Todos los generadores ocultos rotos. Se sube de grado en grado. Cinco sorteos de W. Una masa solo cuenta si es mayor que 10⁻¹² y que 10 √V.
Estabilidad: grado del primer término de W hecho con los vevs, y cuánto se mueven al añadir el grado siguiente.

**4. Puntos.** Los doce de `a2cubed-28-joint` sin cambiar umbrales (el 1 con el grado que se alcance; el 2 por tamaño, como en `a2cubed-alist-walk`: pasa ≤ 10¹⁰ GeV, casi ≤ 10¹²). Octete con los pares de color y triplete débil con los L. Medianas sobre doce sorteos de masas que el paseo no ve.

| punto | pasa si | casi |
|---|---|---|
| 1. F | resuelta hasta grado 8 | hasta 6 o 7 |
| 2. μ | ≤ 10¹⁰ GeV | ≤ 10¹² GeV |
| 3. peso del H_u ligero en el del top | ≥ 0,9 | ≥ 0,3 |
| 4. color (Q, d, octeto) | todos con masa | falta uno |
| 5. e | todos | falta uno |
| 6. L y triplete débil | todos | falta uno |
| 7. fuerzas, fallo en 1/α | ≤ 0,5 | ≤ 1,5 |
| 8. protón dim 5, m_S necesaria | ≤ 10¹⁰ GeV | ≤ 2·10¹¹ |
| 9. protón dim 6, sorteos que pasan | > 50 % | > 10 % |
| 10. up | rango 3; charm/top ≤ 0,03; up/top ≤ 10⁻³ | rango 3 |
| 11. down | rango 3; bottom/top de 10⁻³ a 0,1 | rango 3 |
| 12. leptones | rango 3; tau/bottom de 0,1 a 10 | rango 3 |
| 13. neutrinos (aparte) | el más pesado de 0,03 a 0,5 eV, por balancín con todos los N impares | ≤ 50 eV |

- Los puntos 8 y 9 usan `a2cubed_28_qqql.py`: QQQL y uude directos (se dice hasta cuántos vevs) y por intercambio de todos los tripletes pares.
- **Columna aparte, Higgs afinado:** el H_u del top se deja ligero anulando a mano su masa. Con paridad L y H_d no se mezclan, así que es **un** número elegido, y se cuenta como tal. Los puntos 2 y 3 pasan entonces por elección, no por predicción.
- **Fuerzas:** además del fallo con las masas calculadas, el fallo con el octete y el triplete débil elegidos (dos cantidades más).

**Veredicto.** *Vivo*: un vacío resuelto en el que nada falla y pasan al menos nueve de los doce, en al menos dos de cinco sorteos. *Apartado*: caen todas las clases en el paso 1, o cinco sorteos de las mejores clases dejan siempre algún par sin masa o un punto que falla por encima de tres. *Abierto*: lo demás. «No encontrado» no es «imposible».
Después, si queda tiempo, CAE4CEBD2AE1 con el mismo programa.
