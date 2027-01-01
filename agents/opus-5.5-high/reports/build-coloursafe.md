**Qué se ha construido:** la masa de un escalar como suma de cuatro piezas, en una función; las 80 cuerdas distintas con cerradura leídas con ella; y la cuerda **1:0**, con sus 45 masas de un lazo integradas.
**Qué cambia:** *la 1:0 entra como candidata, aún sin decidir.* Ningún campo con color o carga eléctrica es negativo por sí solo, y sus campos neutros pueden dejar el color en SU(3). Pero a un lazo el vacío casi no empuja hacia ningún lado: no está probado que elija el camino bueno.
**Nuevo:** la causa (la otra mitad de la división, no la fuerza), la cuerda 1:0 y la forma de romper su SU(6). **Comprobación:** la regla de contar frente a masas integradas, que sale peor de lo que se creía.

# build-coloursafe: qué mantiene entero el color

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18660 a R18669, solo propuestas. Un autor, sin lector. Código: `scripts/build_coloursafe.py`. Datos: `data/build_coloursafe.txt`. *La parte A se subió antes de calcular (2ff6986d) y queda sin tocar. Su apuesta A4 acierta en la 4:1 y falla como causa general: sección 2.*

## Para el propietario, por pasos

**Paso 1. El problema.** Un escalar con masa al cuadrado negativa no se queda en cero: se enciende. Si lleva color, rompe la fuerza del color, y eso no ocurre en nuestro universo. Por ahí han caído cinco cuerdas seguidas.

**Paso 2. Cuatro piezas.** Las vibraciones del vacío dan la masa al cuadrado como una suma de cuatro cosas:

- las fuerzas que siente el campo;
- los productos de tres campos en los que entra;
- su carga por la suma de las cargas de todos;
- la *otra mitad*: las partículas que aparecen al quitar las supercompañeras.

**Paso 3. Un ejemplo.** En la 1:0, dos campos con color suman 22 + 12 + 0 − 34,7 = −0,7. Las fuerzas empujan hacia arriba y la otra mitad hacia abajo.

**Paso 4. Quién decide.** Las fuerzas dan siempre algo parecido, entre +12 y +16. *La pieza que cambia de una cuerda a otra es la otra mitad.* De media vale −7 en los campos con color que salen positivos y −23 en los que salen negativos.

**Paso 5. Una trampa.** Una manera de proteger el color es meterlo en una fuerza mayor, SU(6). Entonces hay que romper SU(6) para quedarse con SU(3), el color que conocemos. De las 14 cuerdas en las que nada con carga sale negativo:

- 13 tienen el color dentro de SU(6), y la otra dentro de SU(4);
- en 12 de las 14, los campos neutros *no pueden* hacer esa rotura;
- en las otras dos la hacen a medias.

**Paso 6. La que sí puede.** La siguiente de la lista, la **1:0**, la hace entera. Tiene dos tipos de campos que tiran de SU(6) en sentidos opuestos. Se compensan, y queda SU(3) × SU(2).

**Paso 7. Qué lleva la 1:0.**

- Tres familias exactas: 3 Q, 3 u, 3 d, 3 L y 3 e.
- Cuatro parejas sobrantes de Q, y las cuatro pueden hacerse pesadas.
- Seis Higgs que dan masa a un solo quark pesado cada uno.
- La fuerza oculta SU(8), que es la cerradura.

**Paso 8. Las masas de verdad.** La cuenta rápida dejaba su campo con color más bajo en −0,7, dentro del error. Integrado, ese campo sale +10,3, y el más bajo de todos los que llevan color o carga es otro, con **+7,4**. Ningún campo con color o carga eléctrica es negativo.

**Paso 9. Lo que falta.** Los campos no se encienden solos, sino en grupos cuyas cargas suman cero. Integrados, los tres que importan valen:

- el mejor grupo neutro, −0,2;
- el mejor grupo con color, −0,3;
- el que rompe SU(6) hasta nuestro color, +0,3.

*Es un empate casi en cero.* El error de cada masa es de varias décimas. En la 13:3 la cuenta rápida da −14; aquí casi nada empuja, ni para mal ni para bien.

**Paso 10. Qué decisión permite tomar.** La 1:0 pasa a candidata para el cálculo siguiente, no a cuerda base. Lo decide el término de cuarto grado de la energía a lo largo de esos tres grupos.

## A. A mano, antes de calcular

Cuerda de dos operaciones sobre el giro V: W parte las fuerzas; s quita las supercompañeras. Sin s habría supersimetría. Llamo G₀ a las fuerzas que quedan con V y W. Unidades: g² M_s² ÷ 48π².

**A1. Las cuatro piezas.** m² = Fuerzas + Productos + Traza + División.

- **Fuerzas** = 2r + 4 − 2g. r: raíces que mueven al escalar y siguen siendo fuerza. g: raíces de G₀ que s convierte en un fermión perdido. Las que quita W no cuentan.
- **Productos** = 2 × (parejas de escalares) − 2 × (parejas de fermiones), de la mitad ordinaria.
- **Traza** = ½ p · Σ p, sumada a los escalares ordinarios.
- **División** = choques con los escalares de la otra mitad − 2 × (parejas de fermiones de esa mitad).

**A2. Lo que da la fuerza sola.** Si W corta X, no hay fermión perdido que una color y fuerza débil: g solo cuenta fuerzas ocultas.

| | r | fuerzas, con g = 0 | una operación (gemelos) |
|---|---:|---:|---:|
| Higgs | 1 | +6 | 0 |
| u, d, triplete | 2 | +8 | 0 o +4 |
| Q | 3 | +10 | +4 |
| neutro | 0 | +4 | |
| si el color está en SU(6): (15) | 8 | +20 | |
| (6, 2) | 6 | +16 | |
| (6) | 5 | +14 | |

*Dos operaciones protegen más el color que una:* de 4 a 8 unidades. Y una fuerza mayor que contiene el color lo protege más aún.

**A3. Regla de suma.** En un producto A·B·C de tres escalares la traza suma cero, porque las cargas suman cero. Las fuerzas suman 6 + 10 + 8 = +24 para H, Q y u, menos 2g. No hay razón para que el total sea cero. Además, las familias son fermiones y s quita *sus* escalares: no tienen gemelo ni supercompañero. El producto del top deja solo al Higgs, con −6 por cada uno. **Entonces aquí sí cabe lo que buscamos:** un top da H = 6 − 6 = 0 antes de traza y división, y Q, u quedan en +10 y +8. La traza empuja a H y a la pareja (Q, u) en sentidos contrarios: ponerla algo negativa para H ayuda a los dos.

**A4. Apuesta para 4:1.** Su color está en SU(6) × SU(2). *Apuesto a que la pieza que lo mantiene positivo es la fuerza*, y que el defecto y la virtud son la misma cosa.

**A5. Por qué 4:1 no puede romper sola su SU(6).** El campo neutro que la rompería es una componente de un multiplete de SU(6) que también tiene componentes con color. En el origen todas pesan lo mismo. *Si todo lo que lleva color es positivo, el que rompe SU(6) también lo es.* A un lazo, «nada con color se enciende» y «SU(6) se rompe a SU(3)» se excluyen, salvo que otro campo que se enciende antes lo arrastre. `symbolic`

## 1. La función

`four(Q, fermions, i)` devuelve las cuatro piezas del escalar i. Con ejemplo en la cabecera del programa. El programa comprueba en cada multiplete ordinario que suman la regla de contar. `numerical`

Unidades en todo el informe: g² M_s² ÷ 48π² = 0,00211 g² M_s².

## 2. ¿Qué pieza mantiene el color? `numerical`, con la regla

**En la 4:1, la fuerza.** Sus cuatro multipletes con color:

| | fuerzas | productos | traza | división | total |
|---|---:|---:|---:|---:|---:|
| (15, 3) de SU(6) × SU(3) | +24 | 0 | 0 | −16 | +8 |
| tres (6, 2) | +16 | 0 | 0 | −9,3 | +6,7 |

Comparación con el escalar con carga más bajo de otras cuerdas:

| cuerda | campo | fuerzas | productos | traza | división | total |
|---|---|---:|---:|---:|---:|---:|
| 4:1 | color y débil | +16 | 0 | 0 | −9,3 | +6,7 |
| 1:0 | color | +22 | +12 | 0 | −34,7 | −0,7 |
| 12:0 | débil | +8 | +8 | −10,7 | −25,3 | −20 |
| 10:19 | débil | +8 | +8 | −4 | −32 | −20 |
| 13:3 | eléctrico | +4 | 0 | −2,7 | −57,3 | −56 |

El campo eléctrico de la 13:3 no siente fuerzas grandes y choca con muchos fermiones de la otra mitad. *Es el más expuesto por las dos razones.* En la cuerda 12, el color solo no es el fallo: cae por campos débiles.

**En las 80, la división.** En el fichero hay 444 cuerdas de dos operaciones. Con cerradura en SU(8) son 164, y quitando espejos quedan **80 distintas**. Medias sobre sus multipletes con color:

| | fuerzas | productos | traza | división | total |
|---|---:|---:|---:|---:|---:|
| 403 positivos | 13,9 | 3,0 | 7,3 | −6,9 | 17,3 |
| 173 negativos | 12,2 | 1,8 | −0,7 | −22,7 | −9,4 |
| correlación con el total | 0,28 | 0,10 | 0,55 | **0,70** | |

Respuesta al encargo: *la pieza de la 4:1 es propia de su SU(6), no la causa en todas.* La causa general es la división, y después la traza.

**Peor campo con carga nuestra en las 80:** por encima de +8 en 5; entre −8 y +8 en 21; por debajo de −8 en 54. Con el error de la sección 5, las 21 del medio están *sin decidir*.

## 3. ¿Puede romperse la SU(6)?

**La 4:1, no.** Solo sienten su SU(6) y son neutros seis campos del (15, 3). Con el generador diag(1, 1, 1, −1, −1, −1) todos tiran en el mismo sentido, y D no puede ser cero. `symbolic`, y comprobado con un programa lineal. `numerical`

**En las 80.** Con campos ordinarios y D = 0, la fuerza del color puede llegar a SU(3) en 34. Pido ahora tres cosas a la vez:

- se rompe cada raíz de la fuerza grande que no es color;
- solo hay campos neutros;
- no hay dos campos encendidos en un mismo producto, ni unidos por una raíz. Así F = 0 a primer orden sin cancelaciones.

Lo cumplen **22 de las 34**. Las otras 12 podrían lograrlo con cancelaciones; no lo he probado.

| cuerda | peor campo con carga (regla) | rotura completa |
|---|---:|---|
| 14 seguras | de 0 a +24,7 | ninguna; en 18:18 y 18:0, a medias |
| **1:0** | **−0,7** | **sí** |
| 13:10 | −8,0 | sí |
| 11:0 | −9,3 | sí |
| 13:4 | −11,3 | sí |
| otras 18 | de −12 a −60 | sí |

*La SU(6) que protege el color y los campos que la rompen casi se excluyen en el fichero.* La 1:0 está justo en el borde. Es una cuenta, no un teorema.

**Cambiar solo la operación s de la 4:1.** El fichero ya contiene todas las s con tres familias para su V y su W. Con cerradura hay cinco distintas: 4:0, 4:1 y 4:2 tienen SU(6); 4:19 tiene SU(4) y no se rompe; 4:18 tiene −28. Por eso paso a otra V.

## 4. La cuerda 1:0

**Fuerzas:** SU(6) × SU(2)² × SU(2)⁴ × SU(8) y factores U(1). Sin taquiones a árbol. `numerical`

**Materia.** Todas las familias están en la mitad ordinaria:

| | campos | parejas sobrantes | con masa a primer orden |
|---|---:|---:|---:|
| Q | 7 − 4 | 4 | 4 |
| u | 3 − 0 | 0 | |
| d | 6 − 3 | 3 | 0 |
| L | 13 − 10 | 10 | 9 |
| e | 3 − 0 | 0 | |

*Las tres parejas de d siguen ligeras a primer orden.* Hay que buscarles masa en productos de más campos.

**Cima.** Seis productos Q u H con nueve campos H. Seis Higgs dan masa a un quark pesado cada uno.

**La otra mitad.** Todos sus escalares llevan SU(8). No tiene escalares neutros, y todos salen positivos.

**Los que rompen SU(6).** Dos tipos de campo tiran en sentidos opuestos:

- los dos (2, 15), con masa integrada +10,3;
- el (2, 15*), con +14,0.

Con ellos y los neutros que equilibran las cargas quedan, de nuestra parte, **SU(3) × SU(2)** y factores U(1). La fuerza derecha, que estaba dentro de SU(6), se rompe a la vez.

**Las masas integradas.** Son 45 multipletes. Los valores más bajos, ya en el límite de malla fina (sección 5):

| campo | regla | integrada |
|---|---:|---:|
| neutro solo | −29,3 | −25,4 |
| neutro (2, 2) | −22,7 | −13,9 |
| cuatro neutros dobles | −26,0 | −12,1 |
| dos neutros dobles | −15,3 | −8,1 |
| color y débil (2, 20), dos | +12,0 | **+7,4** |
| color (2, 15), dos | −0,7 | +10,3 |
| 28 de SU(8) | +11,3 | +12,1 |
| color (2, 15*) | +2,7 | +14,0 |
| color (15) | +5,3 | +18,0 |

**Quién va primero.** Es un programa entero cerrado. Cada valor es la media de las masas de un grupo con cargas a cero:

| grupo | regla | integrada, n = 8 | integrada, límite |
|---|---:|---:|---:|
| mejor neutro | −5,1 | −1,15 | −0,18 |
| mejor con al menos 1/5 de color o carga | −4,6 | −1,19 | −0,32 |
| neutro que rompe toda la SU(6) | −4,9 | −0,63 | +0,31 |
| lo mismo sin tocar SU(8) | −0,9 | +7,1 | +7,3 |

- La diferencia entre los dos primeros es 0,14, menor que el error de las masas: **sin decidir**. Tampoco es seguro el signo.
- En el grupo que rompe SU(6), los campos que la rompen entran con la parte mínima que les pido, 1/50. *El vacío los deja encenderse casi gratis, pero no los empuja.*
- El mejor grupo neutro y el que rompe SU(6) encienden el 28. *Eso parte SU(8) en SU(2)⁴ y quita la cerradura.* Conservarla cuesta +7,3. Es el segundo problema abierto de la 1:0.

## 5. Cuánto se equivoca la regla

Frente a las 45 masas de la 1:0: media +5,8, dispersión 7,9, fallo mayor 18,9. En la 13:3 (build-thirteen) el fallo mayor fue 0,050 g² M_s², unas 24 unidades. *El margen de 3 unidades es demasiado optimista; 8 es más justo, y hay fallos de 20.* `numerical`

**Aviso sobre la integral.** El programa coge una malla de n × 2n puntos en la posición de un vértice. Su error baja como 1 ÷ n². Lo comprobé en la 1:0 con tres mallas:

| campo | n = 8 | n = 9 | n = 12 | límite |
|---|---:|---:|---:|---:|
| color y débil (2, 20) | 0,01287 | 0,01346 | 0,01442 | 0,0157 |
| neutro solo | −0,05456 | −0,05436 | −0,05403 | −0,0536 |

El límite sale de n = 8 y 12, y predice el valor de n = 9 con las cuatro cifras. Las masas de la sección 4 son límites de n = 8 y 9 en los campos que deciden.

**En la 4:1 la malla de 8 no sirve.** El mismo campo (6, 2) da 0,370 con n = 8 y 0,168 con n = 12. El límite es 0,007, unas 3 unidades, pero apoyado en solo dos mallas muy lejanas. *No doy masas integradas de la 4:1.* Otras masas de cuerdas de dos operaciones hechas solo con n = 8 piden esta prueba antes de usarse.

## 6. Las cuerdas en las que va primero un neutro

Quién va primero en las 80, con la regla y el programa cerrado:

| primero | cuerdas |
|---|---:|
| un grupo con carga nuestra, por 3 o más | 37 |
| diferencia menor que 3 | 36 |
| nada se enciende | 5 |
| un grupo neutro, por 3 o más | 2 |

En 57 de las 80, además, un campo suelto con carga es más negativo que el mejor grupo neutro. En la 4:1 no: su campo suelto más bajo con carga está en +6,7.

Las 14 en las que nada con carga es negativo, más la 1:0. Todas tienen tres familias, cerradura y fuerza derecha; en todas la fuerza derecha está dentro de SU(6), salvo en la 4:19, donde es un SU(2).

| cuerda | familias por mitad, Q · u | quarks pesados por Higgs | primero (regla) | ¿rompe a SU(3)? |
|---|---|---|---|---|
| 1:0 | 0+3 · 0+3 | uno, en 6 Higgs | empate casi en cero, integrado | sí, sin empuje |
| 4:1 | 0+3 · 0+3 | uno, en 6 | neutro con SU(8), por 2 | no |
| 4:0 | 0+3 · 0+3 | uno, en 6 | nada | no |
| 18:0 | 0+3 · 0+3 | uno, en 8 | con carga, por 3 | a medias |
| 18:18 | 2+1 · 2+1 | uno, en 8 | neutro con SU(8), por 2 | a medias |
| 16:18 | −1+4 · 1+2 | uno, en 2 | neutro, por 8 | no |
| 7:16 | 1+2 · 3+0 | ninguno | neutro, solo | no |
| 0:1 | 1+2 · −1+4 | ninguno | nada | no |
| 0:2 | 1+2 · 1+2 | uno, en 2 | con carga, por 2 | no |
| 0:3 | 1+2 · 1+2 | uno, en 2 | con carga, por 2 | no |
| 0:4 | 1+2 · −1+4 | ninguno | nada | no |
| 6:18 | 1+2 · 1+2 | uno, en 2 | nada | no |
| 6:19 | 1+2 · 1+2 | uno, en 2 | con carga, por 2 | no |
| 16:19 | 1+2 · −1+4 | uno, en 2 | neutro, por 2 | no |
| 4:19 | 1+2 · 3+0 | uno, en 3 | con carga, por 16 | no |

Las cuerdas 16:18 y 7:16 son las únicas en las que un neutro gana con claridad. *Su SU(6) no se rompe con D = 0, y por eso no sirven.*

Las otras que pedía el coordinador (mejor grupo neutro y mejor con carga): 6:1, −0,7 y −4,0; 17:20, −8,0 y −5,3; 13:0, −10,0 y −9,6, con un campo suelto en −24. La 9:20 no tiene la cerradura en SU(8) en esta lectura y queda fuera de las 80.

## 7. Límites

- El programa cerrado prohíbe encender dos campos de un mismo producto. Un grupo con cancelaciones podría bajar más, neutro o con color.
- En los grupos y en D = 0 solo entran campos ordinarios. En la 6:18, la 6:19, la 7:16, la 18:18 y la 4:19 hay campos neutros de la otra mitad que sienten la fuerza grande, con masas de +22 a +51; no los he usado para romperla.
- En la 1:0 los de la otra mitad son todos positivos, de +32 a +44.
- Es la pendiente en el origen. Falta el cuarto grado.
- F = 0 está mirado a primer orden.
- Llevé al límite de malla fina 16 de los 45 multipletes, entre ellos todos los de la tabla; el resto está con n = 8.
- No hay comprobación de las 32 frases. Las que fallan hoy en la 1:0: cerradura conservada y parejas de d pesadas.
- Las masas integradas usan el programa de build-loop20 sin lector independiente.

## 8. Títulos propuestos

- **R18660** `numerical`: en las 80 cuerdas de dos operaciones con cerradura, la pieza que separa los escalares con color positivos de los negativos es la división (correlación 0,70), no la fuerza (0,28).
- **R18661** `symbolic`: en la 4:1 ningún conjunto de escalares ordinarios neutros con D = 0 rompe su SU(6).
- **R18662** `numerical`: de las 14 cuerdas sin escalares con carga negativos en la regla, ninguna llega a SU(3) × SU(2) con campos neutros, D = 0 y F = 0 sin cancelaciones. De las 80, lo hacen 22.
- **R18663** `numerical`: la cuerda 1:0 tiene tres familias exactas, cerradura, y todos sus escalares con color o carga eléctrica son positivos a un lazo; el menor vale 0,0157 g² M_s² (límite de mallas de 8, 9 y 12).
- **R18664** `numerical`: en la 1:0 el mejor grupo neutro y el mejor con color empatan a −0,0004 y −0,0007 g² M_s²; el orden y el signo quedan sin decidir.
- **R18665** `numerical`: la regla de contar falla en la 1:0 con media +5,8 y dispersión 7,9 unidades; el margen de 3 no se sostiene.

## 9. Siguiente paso exacto

El término de cuarto grado a un lazo en la 1:0, a lo largo de tres direcciones: los tres primeros grupos de la sección 4. Después, las tres parejas de d con productos de cuatro y cinco campos.

