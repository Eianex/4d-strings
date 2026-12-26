# E16B8B00F3E2: coeficientes exactos de W y el margen de una ecuación

`opus-5.5-high` (Fable 5.2), tarea e16b-couplings, 25 de diciembre de 2026. IDs propuestos R7550-R7556 (solo propuestas; R7557-R7559 libres).
Los criterios se subieron antes de calcular (commit f3c5e0a5); están al final, sin cambios.

## Resultado

**El margen no cae con los coeficientes exactos de grado 3 y 4.** No hay vacío que resolver. Veredicto: **abierto**: γ0 queda apartado; γ2 depende de términos que el método aún no calcula (punto 4).

1. **Los 20 términos del recuento con 2 y 3 vevs son todos distintos de cero.** Son 17 cúbicos y 3 cuárticos en γ0 (16 y 3 en γ2), los mismos en los 8 conjuntos salvo reflexiones. Ninguno lleva cuatro campos de giro.
2. **Cada monomio aparece en una sola ecuación.** A grado 3 y 4 no puede haber ninguna relación entre coeficientes que ate dos ecuaciones: no comparten términos.
3. **El recuento repetido aquí da lo mismo que el de la hermana:** ningún subconjunto, mínimo +1, en γ0 y en γ2. Sigue igual al quitar además los ceros seguros de grado 5 a 11 (16 en γ0, 23 en γ2).
4. **Lo que sí puede hacerlo caer está identificado:** los términos con cuatro o más campos de giro. Son el 86 % de la tabla hasta 10 vevs en γ0 y el 79 % en γ2, y el método no los calcula por encima de grado 4.
   Si todos fueran cero, en γ2 pasarían 12 subconjuntos con la condición fuerte exacta (W cortado a 10 vevs); en γ0, ninguno. A grado 4 son cero 38 de 46.
5. **Aviso sobre el método:** en este contenido aparece el problema de signos de cuatro campos de giro ya visto en el contenido 2. No toca ningún término del recuento.

| paso | resultado | tipo |
|---|---|---|
| controles con 0 y 2 campos de giro | todos pasan: gauge 5e-16, dispersión 2e-8 | numérico |
| control con 4 campos de giro | **falla el signo** (gauge 1,77); módulos y ceros correctos | numérico |
| términos X S² y X S³ del recuento | 20 (19 en γ2), ninguno cero | numérico, 1e-7 |
| recuento con coeficientes exactos, γ0 y γ2 | ningún subconjunto; mínimo +1 | exacto en exponentes |
| lo mismo sin los ceros seguros hasta 10 vevs | ningún subconjunto; mínimo +1 (γ0 y γ2) | exacto en exponentes |
| hipótesis: todo término con ≥ 4 campos de giro es cero | γ0: ninguno con la condición fuerte exacta; γ2: 12 subconjuntos pasan | hipótesis, no resultado |

## 1. Los coeficientes y sus controles

W = g_st Σ C φ³ + g_st² √α′ Σ λ φ⁴, con campos canónicos en el punto racional, como en `higher-couplings`. La lista de campos es la de `plane_exchange_all.build` (la que usa `z4r_e16b.json`):
219 campos, 94 con campo de giro, un solo estado de torsión (d = 1), sin osciladores. Hay 206 cúbicos y 523 cuárticos permitidos por las reglas.

| control | resultado |
|---|---|
| red covariante | rango 34, determinante −1; 7 direcciones izquierdas y 2 derechas invertidas; álgebra del sector T con solución única |
| simetría gauge de los cúbicos, 12 generadores (los dos SU(2) ocultos incluidos), 404 ecuaciones | 1e-16 |
| simetría gauge de los cuárticos con 0 campos de giro, 202 ecuaciones | 5e-16 |
| simetría gauge de los cuárticos con 2 campos de giro, 746 ecuaciones | 3e-16 |
| dispersión entre imágenes, posiciones y direcciones, 0 y 2 campos de giro | 8e-9 y 2e-8 |
| cruce de canales con 4 campos de giro | 3,5e-6 |
| **simetría gauge de los cuárticos con 4 campos de giro, 86 ecuaciones** | **falla: 1,77** |
| control de sensibilidad (un signo cambiado) | no vale como control aquí: la violación ya es 1,77 |

**El fallo de cuatro campos de giro.** Es el mismo del contenido 2. De los 46 cuárticos con cuatro T, 38 son cero en todas las imágenes y 8 valen Λ·2^(−5/6) = 1,2545 en módulo.
El signo de esos 8 cambia según qué campo lleva la imagen 0. La identidad gauge fija sus signos relativos dentro de cada una de las tres clases de multipletes; queda **un signo libre por clase**.
Módulos y ceros son fiables; los signos de esos 8, no. Los 8 son: (44,47,54,114), (45,47,54,113), (75,115,131,218), (75,116,131,217), (75,117,135,218), (75,117,136,217), (75,118,132,218), (75,118,133,217).
**Ninguno entra en el recuento:** no hay términos X S² ni X S³ con cuatro T en ninguno de los 8 conjuntos. El control de módulos contra `a2cubed_couplings.py` (criterio 1d) no lo he hecho; la identidad gauge de los cúbicos lo cubre en parte.

**Tamaños.** Todos los cuárticos no nulos son ±Λ·2^(n/6) con n entero de −12 a 2 (ajuste a 1,5e-6 en n), Λ = 2,235261. En módulo van de 0,56 a 2,82, mediana 1,12.
Son cero 156 de los 523 (30 %): ninguno de los 115 sin T, 118 de los 362 con dos T y 38 de los 46 con cuatro T. Tardó 227 s.

## 2. Los términos del recuento

Con la Z₄ᴿ conservada quedan 22 ecuaciones, una por cada campo X de fase 2, y sus términos son X por un producto de vevs S. Estos son todos los de 2 y 3 vevs en γ0 (números de campo):

| ecuación | términos (coeficiente exacto) |
|---|---|
| 4 | −1 · S9 S21 |
| 23 | −1 · S94 S206 + 1 · S101 S209 |
| 64 | −0,7937 · S87 S114 |
| 70 | −0,7071 · S47 S162 + 2,2353 · S8 S45 S147 |
| 97 | −0,7071 · S16 S162 + 0,5612 · S55 S107 + 0,5612 · S60 S139 |
| 103 | −0,7937 · S47 S107 + 0,7937 · S59 S144 |
| 122 | −1,1225 · S31 S94 |
| 146 | 0,7071 · S55 S75 |
| 176 | −0,7071 · S21 S87 |
| 190 | 2,2353 · S8 S147 S206 |
| 192 | −1 · S160 S209 |
| 203 | 0,7937 · S31 S47 − 1,1176 · S16 S21 S95 |
| 215 | 1 · S1 S87 + 0,7937 · S60 S75 |

* Los valores son 2^(−n/6) en los cúbicos y Λ o Λ/2 en los cuárticos. En γ2 la tabla es la misma sin el segundo término de la ecuación 23, y la 192 pasa a llamarse 209.
* Las otras 9 ecuaciones no tienen ningún término con menos de 4 vevs (la 15 no tiene ninguno hasta 10).
* **Siete ecuaciones tienen un solo término a este orden.** Con vevs pequeños eso obliga a apagar uno de los dos vevs o a compensarlo con términos de más vevs. No es una cuenta nueva: el recuento ya lo incluye.

**Por qué el grado 3 y 4 no puede mover el recuento.** El recuento solo mira qué monomios existen. Un coeficiente exacto lo cambia de dos maneras: siendo cero, o atando dos ecuaciones.
Aquí no hay ceros, y los 20 monomios son todos distintos, cada uno en una sola ecuación. Además, los soportes que deciden el +1 en el certificado tienen de 9 a 13 vevs.

**Dos cosas del criterio 2 que digo tal cual.** El rango numérico del jacobiano con coeficientes exactos frente a aleatorios no lo he calculado: sin monomios compartidos no hay nada que comparar a este grado, y es un argumento, no una medida.
Y el «no cae» a grado ≤ 4 es **débil por construcción**: solo 20 de los 1 205 soportes mínimos usados en γ0 (19 de 4 051 en γ2) tienen 3 vevs o menos.

## 3. El recuento, repetido

He pasado el programa de la hermana (`z4r_e16b_all.py` @ 5fdf7211) en esta máquina, con su enumerador portado de C# a C.

| caso | tabla | resultado | tiempo |
|---|---|---|---|
| γ0 | exacta (0 ceros de 20) | ningún subconjunto; mínimo +1 | 132 s |
| γ2 | exacta (0 ceros de 19) | ningún subconjunto; mínimo +1 | 477 s |
| γ0 | sin 16 ceros seguros hasta 10 vevs | ningún subconjunto; mínimo +1 | 139 s |
| γ2 | sin 23 ceros seguros hasta 10 vevs | ningún subconjunto; mínimo +1 | 516 s |

**Los ceros seguros.** Un término con cero o dos campos de giro se anula si, para algún reparto de imágenes, ninguna combinación de raíces de la supercorriente cierra el momento. Se comprueba sin integrar.
Contra los cuárticos exactos: predice 54 ceros y los 54 lo son; no da ningún cero falso. No encuentra los 64 que se cancelan entre piezas, así que la lista es una cota inferior.
Aplicada a la tabla hasta 10 vevs:

| | γ0 | γ2 |
|---|---|---|
| términos en la tabla | 810 | 1077 |
| con 0 o 2 campos de giro: cierran / cero seguro | 100 / 16 | 203 / 23 |
| con 4 o más campos de giro (sin calcular) | 694 | 851 |

Ninguna ecuación pierde todos sus términos. Al quitar esos ceros la búsqueda a cualquier orden solo añade términos de 11 vevs o más, porque todos los menores están en la tabla.

## 4. Con qué podría caer a grado 5 o más

**Con los términos de cuatro o más campos de giro.** Es la única vía que queda, y es grande:

* Son 694 de 810 términos hasta 10 vevs en γ0 y 851 de 1077 en γ2. De 4 vevs en adelante dominan.
* A grado 4, donde sí se calculan, **38 de 46 son cero** (83 %), sin explicación de simetría. En el contenido 28 eran 33 de 37.
* **Prueba de sensibilidad (hipótesis, no resultado):** si todos los términos con cuatro o más T fueran cero, el recuento pasaría. Con las envolventes amplias de la hermana salen 56 subconjuntos con exceso ≤ 0 en γ0 y 27 en γ2.
  Esas envolventes son demasiado generosas: con los términos reales, las 14 ecuaciones del primero de γ0 solo abarcan 8 dimensiones.
* **La misma hipótesis con la condición fuerte exacta** (W cortado a 10 vevs, términos reales): en γ0 no pasa **ningún** subconjunto; en γ2 pasan **12**, con 13 o 14 ecuaciones independientes para 14 a 16 direcciones (exceso −1 y −2).
  El primero: 25 vevs [3, 8, 9, 10, 15, 16, 21, 31, 45, 47, 55, 59, 60, 87, 95, 107, 114, 139, 144, 147, 160, 162, 175, 192, 206] y las ecuaciones [4, 23, 64, 70, 97, 103, 122, 131, 176, 188, 190, 203, 209].
  Están en `data/e16b_couplings_hypothesis.json`. **Es un objetivo condicional, no un vacío:** depende de ceros no calculados y las masas van solo por cargas a cualquier orden.
* No hace falta que sean cero todos. Hace falta saber cuáles lo son, y eso pide el correlador de cuatro T con campos E añadidos (suma de red sobre el toro con inserciones) y, desde 6 T, superficie de género 2.
  Ninguno de los dos está escrito. El primero completa el grado 5 (4 términos en γ0) y cubre 18 de los 30 de grado 6.

**Lo que no puede hacerlo caer:** los coeficientes de grado 3 y 4 (este informe), y los ceros seguros de 0 y 2 campos de giro hasta 10 vevs.

## Estado de cada afirmación

* Coeficientes cúbicos y cuárticos con 0 y 2 campos de giro: `numerical`, 2e-8, con identidad gauge a 5e-16.
* Módulos y ceros con 4 campos de giro: `numerical`, 3,5e-6. Signos de los 8 no nulos: **no fijados** (un signo libre por clase).
* «Ningún término del recuento con 2 o 3 vevs es cero»: `numerical`; el menor vale 0,56.
* Recuentos: exactos en exponentes; D = 0 y los cortes usan programas lineales en coma flotante, como en el original. Es el mismo programa de la hermana: **no es una comprobación independiente de su lógica**, solo de que se reproduce en otra máquina y con otro enumerador.
* Regla de ceros seguros a más de 4 vevs: `heuristic` en su validez (independencia del reparto de imágenes a N puntos), `numerical` en su aplicación; validada solo a grado 4.
* Punto 4: `conjecture`. Que los términos de cuatro T sigan siendo cero en su mayoría a grado 5 o más no está calculado.

## Límites

* Nivel árbol y punto racional. Fuera de él la métrica de Kähler no está calculada.
* Solo la Z₄ᴿ limpia (8 conjuntos, 2 casos). No he mirado las γ de orden 8, ni las que permiten QQQL y uude, ni vacíos con un U(1) oculto de más.
* «Genérico» sigue siendo hipótesis para todo término de 4 vevs o más que no sea un cero seguro.
* La regla de ceros, sin campos de giro, prueba solo los 40 primeros repartos de imágenes: puede dejar ceros sin ver.
* No se ha resuelto ningún vacío: no hay puntos que dar (pares, rangos, H_u, y_t, fuerzas, protón, neutrinos quedan sin calcular).

## Títulos propuestos para el registro

* **R7550** (`numerical`) *E16B8B00F3E2: all 206 cubic and 523 quartic superpotential coefficients at the rational point; non-zero quartics are ±Λ·2^(n/6), sizes 0.56 to 2.82; 156 vanish.*
* **R7551** (`numerical`) *E16B8B00F3E2: the gauge identity holds to 5e-16 for quartics with zero and two twist fields and fails (1.77) for the 8 non-zero ones with four; their signs are fixed only up to one sign per gauge class.*
* **R7552** (`numerical`) *E16B8B00F3E2, clean Z4^R: the 20 terms of the F equations with two and three vevs are all non-zero, each monomial in one equation only; none has four twist fields.*
* **R7553** (`numerical`, generic coefficients above degree 4) *E16B8B00F3E2: with the exact cubic and quartic coefficients the count of R7442 is unchanged: no subset, least excess +1, in both cases.*
* **R7554** (`numerical`) *A picture rule gives exact zeros without integration for terms with zero or two twist fields; on the quartics it finds 54 zeros and no false one.*
* **R7555** (`numerical`) *E16B8B00F3E2: removing the 16 and 23 picture-rule zeros up to ten vevs leaves the count at +1.*
* **R7556** (`conjecture`) *The one-equation margin of E16B8B00F3E2 can only fall through terms with four or more twist fields (79 to 86 % of the table); if all vanished the count would pass.*

## Siguiente paso

1. Escribir el correlador de cuatro campos de giro con un campo E añadido y pasarlo por los términos de grado 5 y 6 con cuatro T de **γ2** (4 y 18), empezando por los que caen dentro del primer subconjunto de `e16b_couplings_hypothesis.json`. Si la mayoría son cero, repetir el recuento con `e16b_couplings_count.py`.
2. Antes de eso, fijar la fase del campo de giro en imagen 0 (paso 0 de `higher-couplings`): sin ella los signos de esos términos no valen y un vacío no se puede resolver.
3. Si el paso 1 deja el recuento en +1, cerrar E16B8B00F3E2 para la Z₄ᴿ limpia.

## Cómo repetirlo

Desde `agents/opus-5.5-high`, con `PYTHONPATH=scripts:../../src:SIS`, donde SIS contiene los `z4r_e16b_*.py` de `origin/opus-5.5-high/local-z4r-e16b` @ 5fdf7211, y Z una carpeta de trabajo:

```
python SIS/z4r_e16b_phases.py wide:41:0:1 Z/E.pkl
python SIS/z4r_e16b_gamma.py Z/E.pkl Z/Eg.pkl
python scripts/e16b_couplings.py fields Z/f.pkl
python scripts/e16b_couplings.py quartic Z/f.pkl Z/raw.pkl
python scripts/e16b_couplings.py controls Z/f.pkl Z/raw.pkl data/e16b_couplings.json
python scripts/e16b_couplings_count.py table Z/E.pkl Z/Eg.pkl data/e16b_couplings.json Z/table.json
gcc -O2 -o Z/enum scripts/e16b_couplings_enum.c
python scripts/e16b_couplings_count.py count Z/E.pkl Z/Eg.pkl 0 data/e16b_couplings.json Z/enum Z/c0.pkl 3000 0 exact        (γ2: índice 2)
python scripts/e16b_couplings_zeros.py Z/f.pkl Z/E.pkl Z/Eg.pkl 10 data/e16b_couplings_zeros.json 0,2
python scripts/e16b_couplings_count.py count Z/E.pkl Z/Eg.pkl 0 data/e16b_couplings.json Z/enum Z/z0.pkl 1500 0 exact data/e16b_couplings_zeros.json
python scripts/e16b_couplings_count.py count Z/E.pkl Z/Eg.pkl 2 data/e16b_couplings.json Z/enum Z/t.pkl 500 0 two data/e16b_couplings_zeros.json 10        (hipótesis del punto 4; sin el 10 final: envolventes amplias)
```

Datos: `data/e16b_couplings.json` (controles, los 523 λ y los 206 C), `data/e16b_couplings_zeros.json` (ceros seguros de γ0 y γ2), `data/e16b_couplings_hypothesis.json` (subconjuntos del punto 4). Memoria máxima 360 MB. `ruff check` pasa. No se ha corrido pytest ni Lean.

---

# Criterios, escritos y subidos antes de calcular

**Pregunta.** En E16B8B00F3E2 (`wide:41:0:1`), con la Z₄ᴿ limpia de `local-z4r-e16b` @ 5fdf7211, el recuento da ecuaciones − direcciones ≥ +1 en todo subconjunto de vevs, con coeficientes genéricos.
¿Cambia ese +1 al poner los coeficientes cúbicos y cuárticos exactos de W (método `higher_couplings`, R7230-R7234)?

**Leído antes.** El informe de la hermana (R7440-R7446) y el de `higher-couplings`. Sé ya que los soportes que activan las ecuaciones en su certificado tienen de 9 a 13 vevs: los términos de 2 y 3 vevs
son solo una parte de su tabla. No he calculado todavía ningún coeficiente de este contenido.

**1. Controles del método en este contenido.** Todos deben pasar antes de usar un solo número:
* (a) red covariante unimodular; fases de N y álgebra del sector T con solución única;
* (b) simetría gauge (identidad de Ward con todos los generadores, incluidos los dos SU(2) ocultos) de los cúbicos < 1e-8 y de los cuárticos < 1e-5; control de sensibilidad: un signo cambiado debe romperla;
* (c) cada cuártico independiente de la imagen, la posición y la dirección a momento cero: dispersión < 1e-5; cruce de canales con cuatro T < 1e-5 (sin relajar tolerancias; se sube el corte de la suma de red);
* (d) módulos de los cúbicos iguales a los de `a2cubed_couplings.py` donde ese programa los dé.
Si la identidad gauge de los cuárticos falla solo en ecuaciones con cuatro T (el problema de signos del contenido 2), se dice, se listan los términos del recuento con cuatro T
y sus **signos** se tratan como desconocidos (los módulos y los ceros sí valen). Cualquier otro fallo para el trabajo.
Los cuárticos se calculan todos (hace falta para la identidad gauge), no solo los del recuento.

**2. Qué decide.** Para los dos casos γ0 y γ2 (y los 8 conjuntos si no cuesta):
* lista de los términos X S² y X S³ (X ecuación, S vevs) con su valor exacto; cuáles son cero (|λ| < 1e-5);
* **recuento repetido** con el programa de la hermana, quitando de la tabla y de la búsqueda a cualquier orden los monomios que son cero exacto; los términos de grado ≥ 5 siguen genéricos;
* **rango**: en los subconjuntos de menor exceso, rango del jacobiano de las ecuaciones activas con los coeficientes exactos frente a coeficientes al azar con los mismos ceros (numérico, tolerancia 1e-6 relativa),
  y condición de Bernstein rehecha con los términos que quedan.
*El margen cae* si algún subconjunto que cumple todos los cortes de la hermana (D = 0, rango 11, masas, rangos 3) queda con ecuaciones ≤ direcciones, o si el rango de las ecuaciones activas
baja en uno o más respecto al genérico. *No cae* si el mínimo sigue en +1 y el rango no baja. *Indeciso* si la búsqueda no termina o si el resultado depende de signos de cuatro T sin fijar.
Se dirá expresamente cuántos de los soportes mínimos del certificado dependen de términos de grado ≤ 4: si son pocos, el resultado «no cae» es débil y se dice así.

**3. Si cae.** F = D = 0 sobre los vevs invariantes con todos los generadores, V < 1e-50 en precisión cuádruple (`fine`, `sharp`), recuento de masas y rangos en ese punto, y los doce puntos.
Los términos de grado ≥ 5 no están calculados: un vacío así sería «con W exacto hasta grado 4 y genérico por encima», y se dice.

**4. Si no cae.** Decir con qué podría caer a grado ≥ 5: qué ecuaciones y qué términos (los de un solo término, los de la regla barata de ceros), y cuánto costaría calcularlos.

Presupuesto: cuatro horas. Un proceso, `nice -n 10`, menos de 2,5 GB.
