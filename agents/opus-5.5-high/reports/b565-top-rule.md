# B565D9970A05: ¿puede vivir el quark top con todos los pares pesados?

Tarea `b565-top-rule`, `opus-5.5-high` (Opus 5.6), 25 de diciembre de 2026. IDs propuestos R7510 a R7519. Un solo código; nadie más lo ha comprobado. Los criterios, subidos antes de calcular (83181b23), están al final sin cambios.

## Resultado

**Abierto, y mejor que ayer: hay dos vacíos con el quark top y todos los pares extra con masa a la vez, resueltos con V de 1 a 4·10⁻⁶⁰ hasta grado 8. Al añadir el grado 9 no se ha podido conservar ninguno.** *Numerical, búsqueda; «no encontrado» no es «imposible».*

1. **El mejor vacío** (clase 18, semilla 1). Yukawa del top 0,79, con el H_u ligero igual al del top (peso 1,00). Todos los pares Q, d, e y L, el triplete débil y el octete tienen masa. μ = 4·10³ GeV. Están rotos los 14 U(1) y los 24 generadores ocultos. Ninguno de los cinco vacíos de `b565-walk` tenía las dos cosas. Con otro sorteo de los coeficientes de grado 5 o más (semilla 2) sale otro igual en esto: y_t 0,79 y todo con masa.
2. **Lo que falla en él.** Las fuerzas no se unen (fallo de 3,0 en 1/α; límite 0,5). El protón decae demasiado por dimensión 6. El quark up sale casi sin masa (up/top 5·10⁻¹⁴).
3. **Grado 9: no aguantan.** Con los términos de grado 9 (cuatro sorteos en el primero, dos en el segundo) no aparece ningún cero exacto con los mismos campos: queda alguna ecuación sin equilibrar. En el primero, al seguir la solución, varios vevs caen hacia cero (hasta 10⁻²⁶) y un d baja a unos pocos GeV, sin llegar a un cero certificado. El top se mantiene.
   Un paseo hecho directamente a grado 9 tampoco da todo a la vez: de 28 arranques con todos los U(1) rotos, los 28 tienen y_t ≥ 0,4 y a todos les faltan al menos tres masas. El mejor final deja un d sin masa.
4. **La regla W → −W no se aplica a este modelo.** No quita ningún término y el techo de las 25 clases queda como estaba.
5. **Por qué fallaba el top antes.** En las clases 0 a 20 que pasan el techo, el Q del top no tiene ningún término de masa hasta seis vevs: está protegido. En las clases 21 a 30 lo tiene con un solo vev, y las dos clases andadas ayer (23 y 24) eran de estas.
6. **La prueba entera barata no cierra el contenido:** cae una sola clase de 25 (la 15).

## Tabla de los doce puntos

Medianas de doce sorteos de masas que el paseo no vio. ✔ pasa, ~ casi, ✘ falla. 1/√α′ = 1,36·10¹⁸ GeV. Las columnas del contenido 28 y de 23/1 vienen de `b565-walk` y no se han recalculado. De los cinco vacíos antiguos solo 23/1 resuelve todas las ecuaciones una a una (lo confirma `vacua-recheck`); los otros cuatro no se comparan.

| punto | contenido 28, mejor | B565, 23/1 | **B565, 18/1 (grado 8)** | B565, 18/2 (grado 8) |
|---|---|---|---|---|
| 1. F = 0 | ✔ hasta 8 | ✔ hasta 8; a grado 9 se mueve 0,2 | ✔ hasta 8, V = 10⁻⁶⁰; a grado 9 no aguanta | ✔ hasta 8, V = 4·10⁻⁶⁰; a grado 9 no aguanta |
| 2. μ | ~ 8·10¹¹ GeV | ✔ 8·10⁹ | ✔ 4·10³ | ~ 9·10¹⁰ |
| 3. peso del H_u del top | ✔ 1,00 | ✘ 10⁻¹² | ✔ 1,00 | ✔ 1,00 |
| 4. color | ✔ | ✔ | ✔ octete 9·10⁹, d más ligero 5·10⁷ | ✔ octete 10⁸, d más ligero 1,5·10⁷ |
| 5. pares e | ✔ | ✔ | ✔ | ✔ |
| 6. L y triplete débil | ✔ | ✔ | ✔ L más ligero 1,5·10⁷, triplete 10¹⁰ | ✔ L 3·10¹¹, triplete 10⁸ |
| 7. fuerzas, fallo en 1/α | ✘ 6,3 | ~ 1,3 | ✘ 3,0 | ✘ 3,3 |
| 7b. con octete y triplete elegidos a mano | – | 0,15 | 0,9 | 1,0 |
| 8. protón dim 5, m_S necesaria | ✔ 3·10⁸ | ✔ 4·10⁷ | ~ 10¹¹ | ✘ 10¹² (roza en el 33 %) |
| 9. protón dim 6 | ~ 33 % | ✔ | ✘ 10¹⁸ veces el límite | ✘ 10³ veces |
| 10. up | ✔ | ✔ (pero y_t = 0,002) | ✘ charm/top 0,021; up/top 5·10⁻¹⁴ | ✘ up sin masa |
| 11. bottom/top | ~ 0,59 | ~ 0,09 | ✔ 0,021 | ✘ 0,010, pero rango menor que 3 |
| 12. tau/bottom | ✔ 0,69 | ~ 0,07 | ✔ 0,52 | ✔ 8,3 (58 %) |
| 13. neutrino más pesado | no medido | ✔ 0,21 eV | ~ 8·10⁻⁴ eV | ~ 5·10⁻³ eV |
| y_t | 0,8 | 0,002 | **0,79** | 0,79 |

En 18/1 pasan ocho de los doce puntos, uno roza y fallan tres (7, 9 y 10). En 18/2 pasan seis, uno roza y fallan cinco. Es *abierto* según los criterios, no *vivo*.

## Qué se calculó

**0. La regla W → −W** (`b565_top_rule_symmetry.py`, *numerical*, comparación exacta de la red). B565 es el caso 13. No hay ningún elemento con determinante −1: los más próximos fallan en uno de cinco bloques. Con determinante +1 solo aparecen la identidad y el propio giro. Control: la identidad sale en los 168 modelos del caso, y 41 de ellos sí tienen la regla.

**1. Prueba por clase** (`b565_top_rule_sets.py`, programa entero). Se piden a la vez top cúbico, H_u y Q ligeros, todos los pares con masa, D = 0 y ninguna ecuación F de un solo término. Hay conjunto en 24 clases; la 15 no tiene.
Añadí una prueba más dura que no estaba en los criterios: con un peso común en los términos de W, F = 0 obliga a W = 0. Si además los coeficientes son genéricos, todos los términos de W deben estar apagados.
- No hay solución en las clases 0, 1, 3, 8, 9, 12, 13, 14, 16, 19 y 20 (una componente por multiplete oculto), ni en 5, 17 y 29 si se piden además vevs pequeños.
- **Esto no es una cota de verdad, y el vacío de la clase 18 enseña por qué.** En él hay 1524 términos de W encendidos con peso común. Se agrupan en 29 combinaciones de multipletes ocultos, y cada grupo se cancela por separado (10⁻¹⁵ relativo). En el de la semilla 2 son 22 términos en dos grupos, y pasa lo mismo. Los coeficientes no son genéricos: la simetría oculta los relaciona. La prueba no ve estas soluciones, así que esas clases no caen.

**2. Coeficientes exactos** (`b565_top_rule_couplings.py`, *numerical*). Cúbicos y 520 de los 556 cuárticos permitidos por las reglas de selección. Salen 27 nulos, ninguno en W (6 `1 1 Q Q̄`, 15 `1 1 d d̄`, 6 `1 L Q d`). Tamaños de 0,37 a 2,51, mediana 1,77. El control gauge da 4·10⁻¹⁶ y, al cambiar un signo a propósito, 3,5. Los otros 36 tienen estados con osciladores y siguen al azar, igual que todo desde grado 5.

**3. Paseo** (`b565_top_rule_walk.py`), con y_t ≥ 0,4 exigido antes que nada y cada ecuación resuelta frente al tamaño de sus propios términos (`b565_top_rule_true.py`).

| clase, semilla, grado | arranques con y_t ≥ 0,4 | de ellos, todos los pares con masa | final |
|---|---|---|---|
| 18, 1, 8 | 55 | 1 | todo con masa, y_t 0,79 |
| 18, 1, 9 | 28 | 0 | un d sin masa, y_t 0,79 |
| 18, 2, 8 | 34 | 1 | todo con masa, y_t 0,79 |
| 6, 1, 8 | 1 | 0 | y_t 0,63, el par Q sin masa; V = 10⁻²⁶, no resuelto |
| 3, 1, 8 | 285 | 0 (faltan cinco o más) | sin paseo largo |
| 21 | sin arranque resuelto en 6229 intentos | – | – |

## Primero lo que salió mal

- V < 10⁻³⁰ no certifica un vacío. Mi primer vacío de la clase 3 pasaba ese corte y, resuelto ecuación por ecuación, perdía el octete. Desde entonces solo cuento ceros con residuo relativo de 10⁻⁹ o menor y V < 10⁻⁵⁰ (`fine` y `sharp` de `su3_551d_walk.py`).
- El vacío bueno se quedaba en V = 8·10⁻⁴⁷ hasta hacer los coeficientes invariantes con más cifras (`sharp`); cambian 4·10⁻⁹ y las masas no se mueven.
- `b565_top_rule_hinge.py`, un intento de fijar primero los equilibrios de F, no dio nada útil: 1 resuelto de 200, con masas nulas.

## Desviaciones de los criterios

- Paseos de 5 a 10 minutos por sorteo, no de 20 por clase. El tiempo se fue en la prueba con W = 0 y en los ceros exactos.
- Orden de clases 3, 18, 21 y 6: primero las que tienen el Q del top protegido.
- El corte de V pasó de 10⁻³⁰ a 10⁻⁵⁰ por aviso del coordinador.

## Estado de cada afirmación

- *Numerical:* ausencia de la regla W → −W, coeficientes cúbicos y cuárticos, conjuntos, vacío y sus masas.
- *Numerical, programa entero en coma flotante:* la caída de la clase 15, hasta seis vevs y F hasta grado 6.
- *Heuristic:* la prueba con W = 0, por lo dicho arriba.
- *Conjecture:* que el grado 9 quite siempre alguna masa. Se han mirado de dos a cuatro sorteos por vacío y un paseo.

## Límites

- Los términos de W de grado 5 o más tienen coeficientes al azar. El grado 9 puede dar otra respuesta con los exactos.
- No está fijado el signo relativo entre las dos componentes débiles de H, ni 36 cuárticos con osciladores.
- Dos vacíos con todo, de un arranque entre 55 y otro entre 34. Las masas más ligeras (10⁷ GeV) salen de términos de muchos vevs.
- Quedan sin andar 18 de las 24 clases, entre ellas las otras con el Q del top protegido.
- Fuerzas a un lazo con el desplazamiento medio de dos. Una torsión, un código. No se ha lanzado pytest ni Lean.

## Títulos propuestos para el registro (solo propuestas)

- **R7510** (numerical): *B565D9970A05 has no W -> -W lattice symmetry of the plane-exchange type; 41 of the 168 models of its case do.*
- **R7511** (numerical): *In B565D9970A05 the Q of the cubic top has no mass term up to six vevs in the surviving classes 0-20, and one with a single vev in classes 21-30.*
- **R7512** (numerical, integer program): *24 of 25 matter-parity classes of B565D9970A05 have D-flat sets with the cubic top, a light top H_u, a light top Q and all pairs matched; class 15 has none with F to degree 6.*
- **R7513** (numerical): *Exact cubic and 520 of 556 quartic couplings of B565D9970A05; 27 allowed quartic couplings vanish, none in W.*
- **R7514** (numerical, search): *B565D9970A05, class 18, has two F = D = 0 vacua to degree 8 (V = 1e-60 and 4e-60, two draws of the higher terms) with y_t = 0.79, a pure top H_u and every extra pair massive; unification, dimension-6 proton decay and the up quark fail in both.*
- **R7515** (numerical, search): *No nearby exact zero of either vacuum was found after adding random degree-9 terms; a direct degree-9 walk keeps the top but leaves a d pair massless.*
- **R7516** (numerical): *In the two class-18 vacua W vanishes separately in each group of hidden multiplets (29 groups with 1524 terms on; 2 groups with 22), so generic-coefficient arguments (all W terms off) do not bound these vacua.*

R7517 a R7519 quedan sin usar. R7252 (dos de cinco vacíos con todos los pares con masa) baja a uno de cinco; lo lleva `vacua-recheck`.

## Siguiente paso exacto

Resolver la clase 18 a grado 9 buscando que cada grupo de multipletes ocultos se anule por separado: escribir W en términos de combinaciones invariantes (las 2 o las 29 de los vacíos y las nuevas de grado 9) y pedir F = 0 sobre ellas, en vez de partir de fases al azar. Si sale un cero con todos los pares con masa, repetir la tabla con cinco sorteos. Si no, pasar a las demás clases que protegen el Q del top y no se han andado: 7 primero, luego 5 y 17.

## Cómo repetirlo

`PYTHONPATH=src:agents/opus-5.5-high/scripts`, desde `agents/opus-5.5-high/scripts`:

```
b565_walk.py table ../data/b565_classes.json 18 T18.pkl 9 7 6 5 6
b565_top_rule_walk.py exact T18.pkl X18.pkl
b565_top_rule_walk.py walk X18.pkl 1 270 W.json 8 300 POOL.jsonl
```

Los dos vacíos certificados están en `data/b565_top_rule_vacua.json`, los conjuntos en `data/b565_top_rule_sets.jsonl` y la prueba con W = 0 en `data/b565_top_rule_exact.jsonl`. `POOL.jsonl` lo escribe `b565_top_rule_sets.py pool`. Los programas del paseo se cortan por tiempo: otra máquina puede acabar en otro punto; los vacíos guardados se pueden volver a comprobar con `certify`.

---

# Criterios, escritos y subidos antes de calcular

**Leído antes de escribirlos.** `b565-walk` (R7250-R7255), `a2cubed-28-z4r` (R7500-R7507), `local-plane-exchange` (R7380-R7386) y `higher-couplings` (R7230-R7234). El archivo `data/plane_exchange.json` ya contiene una fila de este modelo: caso 13, sin W → −W. Es el dato de otro agente; el paso 0 lo comprueba, no lo descubre.

**0. La regla.** Prueba exacta de red (`plane_exchange_test.py`) sobre la definición publicada, con las dos clases de determinante. *Aplica* si hay algún elemento con determinante −1; si además conserva el marco del Modelo Estándar, se calculan las cargas de los campos y se quitan los términos prohibidos.
Controles: con determinante +1 debe salir la identidad; en el mismo caso 13 debe haber algún modelo con «sí». Se mira también si hay medias vueltas con determinante +1 distintas de la identidad: serían otra regla, sin signo en W.
Si no aplica, las listas de términos de `b565-walk` no cambian por ella y el techo de las 25 clases queda como estaba.

**1. Prueba entera por clase.** Para cada una de las 25 clases: ¿existe un conjunto de campos pares encendidos con todo esto a la vez?
* (a) *H_u ligero con componente en el del top (multiplete 33).* Por el teorema de König: hay un grupo R de filas H_u, con la 33 dentro, que solo toca |R| − 1 columnas H_d. Todos los términos de las demás entradas de R, hasta 6 vevs, apagados. Incluye las mezclas, no solo la fila 33 nula.
* (b) *Q ligero con componente en el del top (multiplete 64):* alguna entrada Q̄ Q_j encendida con j distinto de 64.
* (c) *Todos los demás pares con masa:* emparejamiento completo de d, e (menos el que se come el vector), L, octete y triplete débil, hasta 6 vevs.
* (d) D = 0 en los U(1) con el término de Fayet–Iliopoulos y todo U(1) roto.
* (e) F débil hasta grado 6: ninguna ecuación F de un campo par con un solo término encendido.

Se resuelve por etapas: a+b+c, luego +d, luego +e. Programa entero (HiGHS), un proceso.
Una clase *cae* solo si el programa **demuestra** que no hay solución en alguna etapa. Si se agota el tiempo (300 s por clase y etapa) queda *sin decidir*, y no cae. Los conjuntos hallados se comprueban aparte con rangos genéricos.
Si caen todas, se cierra y el veredicto es apartado. La cota vale hasta 6 vevs, con H_u ligero por reglas y no por un número afinado.

**2. Coeficientes.** Cúbicos con su módulo exacto, como antes. Los cuárticos exactos solo si `higher_couplings_*.py` acepta este modelo (un solo estado de giro, sin osciladores) y pasa el control gauge de los cuárticos con violación < 1e-9 en menos de una hora. Si no, al azar, y se dice.

**3. Paseo**, solo en las cuatro clases mejores de las que sobrevivan: 20 minutos por clase.
Cada punto debe cumplir y_t ≥ 0,4 desde el principio; el coste de lo demás solo cuenta cuando eso se cumple. Resuelto solo con V < 1e-30, todos los generadores, y continuación a grado 9. Una masa cuenta si pasa de 1e-12 y de 10 √V.
Orden de las clases: primero las que tienen conjunto con a+b+c+d+e; entre ellas, menos vevs en la masa Q̄ Q_j frente a Q̄ Q_64, y después más vevs en μ.

**4. Tabla** de los doce puntos sin cambiar umbrales, frente a los cinco vacíos de `b565-walk` y el contenido 28.

**Veredicto.** *Vivo:* un vacío resuelto con y_t ≥ 0,4, todos los pares con masa y H_u ligero el del top (peso ≥ 0,9), con ningún punto en fallo y al menos nueve de doce, en dos sorteos. *Abierto:* existe un vacío resuelto con y_t ≥ 0,4 y todos los pares con masa pero falla algún otro punto, o quedan clases sin decidir y sin andar. *Apartado:* caen todas las clases en el paso 1, o las cuatro mejores no dan ningún vacío así. «No encontrado» no es «imposible».
