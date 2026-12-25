# Coeficientes exactos de W por encima del orden cúbico, clase A₂³

Tarea `higher-couplings`, opus-5.5-high (Opus 5.6), 24 y 25 de diciembre de 2026. Contenido 28, con control en el 2 (un control falla allí, ver abajo).

## Resultado

1. **Los 563 coeficientes cuárticos del contenido 28 están calculados.** Los que no son cero valen todos ±Λ·2^(n/6), con n entero de −9 a 1 y Λ = Γ(1/3)³ / (2√3 Γ(2/3)³) = 2,235261. En tamaño: de 0,79 a 2,51, con mediana 1,58 por clase de multipletes.
2. **«De orden uno» se sostiene** a órdenes 4 y 5. No hay supresión común ni crecimiento fuerte.
3. **151 de los 563 (27 %) son cero aunque las reglas usadas los permiten.** Son 30 de las 156 clases. Este es el fallo real de los sorteos: el tamaño era razonable, el patrón no.
4. **En quintos ocurre lo mismo:** son cero 176 de los 392 términos sin campos de giro (45 %) y al menos 146 de las 534 clases con dos.
5. **Efecto en los vacíos ya publicados:** cambia números por factores 1,2 a 4 y no salva nada que estuviera descartado. El intercambio de tripletes incluso sube.
6. **Alcance:** exacto hasta orden 4; parcial a orden 5; orientativo a orden 6. A órdenes 7 y 8 el método, tal como está, **no da coeficientes utilizables**.

## Qué se calcula

W = g_st Σ C φ³ + g_st² √α′ Σ λ φ⁴ + g_st³ α′ Σ μ φ⁵, a nivel árbol y en el punto racional SU(3)³.

* C, λ y μ son derivadas de W: si un campo se repite n veces, el monomio lleva 1/n!.
* λ = I/2π y μ = I/(2π)², con I la integral de la amplitud sobre la esfera.
* Los campos son canónicos: métrica de Kähler igual a 1 en el punto racional, en coordenadas normales de Kähler. Fuera de ese punto la métrica no se ha calculado.
* Con vevs en unidades de 1/√α′ y un g_st común sacado fuera, los coeficientes efectivos son g_st·λ y g_st²·μ. Con g_st entre 1,1 y 1,5, un término de un vev es típicamente 2 a 2,5 veces mayor que el 1 que ponían los sorteos.

**Correladores.** En la derecha los giros de orden 3 son desplazamientos y solo queda la involución N. Un campo es E (exponencial más imagen) o T (con campo de giro de orden 2).

| Campos T | Correlador | Estado |
|---|---|---|
| 0 | productos de potencias; funciones Gamma a 4 puntos, KLT con ₃F₂(1) a 5 | cerrado |
| 2 | potencias en la cubierta doble z = w² | cerrado a 4 puntos; Monte Carlo desde 5 |
| 4 | suma de red sobre un toro | a 4 puntos; **falta** con campos E añadidos |
| 6 | superficie de género 2 | **falta** |

La amplitud de campos todos quirales no tiene intercambio sin masa a momento cero, así que no hay polo que restar. Se comprobó: el límite no depende de la dirección en (s, t).

## Controles (contenido 28)

| Control | Resultado |
|---|---|
| Red covariante de rango 34 | determinante −1; cociclos, levantamiento de N y álgebra T con solución única |
| Cúbicos | los 217 coinciden en módulo con los publicados |
| Intercambio ψψ̄φφ̄, 100 pares | residuos de vector, fermión y gaugino iguales a Q·Q′, −ΣC² y el esperado, a 1e-8; fija K y da y = g_st C |
| Imagen, posiciones y dirección a momento cero | dispersión 1,4e-6, dominada por los términos con 4 T; ~1e-10 en el resto |
| Cruce de canales con 4 T | error ≤ 3,5e-6 |
| Simetría gauge, 10 generadores, 1458 ecuaciones | violación 5e-16; cambiar un solo signo la sube a 1,58 |
| Quintos sin T, dos ordenaciones | dispersión 2,5e-10; el Monte Carlo coincide |
| Quintos con 2 T, dos imágenes, 40 comparaciones | desviación cuadrática media 1,1 sigmas, máxima 3,0; diferencia relativa ≤ 3,3 % |

**Contenido 2 (10 + 2 direcciones invertidas): un control falla.**

* Pasa: intercambio en 76 pares (error máximo 6e-9); cúbicos con simetría gauge a 8e-17; los 903 cuárticos independientes de imagen y posición a 2e-6; todos los no nulos son otra vez ±Λ·2^(n/6), con n de −12 a −2.
* **Falla:** la simetría gauge de los cuárticos se viola en 8 de 1732 ecuaciones, con valor 0,887. Las 8 mezclan solo términos con cuatro T. Los módulos son correctos y los signos relativos no: al permutar los cuatro campos de giro el signo cambia. Falta una fase del campo de giro en imagen 0 que no he fijado.
* Alcance del fallo: en el contenido 2, los signos de los 20 cuárticos no nulos con cuatro T no son fiables. Los 848 con cero o dos T no entran en las ecuaciones que fallan.
* En el contenido 28 la misma comprobación pasa (5e-16) y es sensible a esos términos: cambiar el signo de cualquiera de sus 4 cuárticos no nulos con cuatro T sube la violación a 1,77. Un signo común a los cuatro no lo detecta esta prueba.
* Números del contenido 2: 903 monomios, 172 cero (19 %), 74 de 371 clases; tamaño de 0,56 a 1,77, mediana 0,89. Tardó 2461 s. Datos en `higher_couplings_2.json`, con el aviso sobre los signos de cuatro T.

**Fallos corregidos por el camino.** La fórmula con 4 T llevaba escritas a mano las 7 + 2 direcciones invertidas del contenido 28; el cruce falló en el 2 y ahora las lee de la red. En el mismo contenido, el corte 14 de la suma de red dejaba un error de 2e-5, mayor que la tolerancia de 1e-5. No se relajó la tolerancia: el corte sube a 18 cuando hace falta (error 4e-8). Los valores del 28 no cambian.

## Cuárticos del contenido 28

| Campos T | Monomios | Cero |
|---|---|---|
| 0 | 71 | 0 |
| 2 | 455 | 118 |
| 4 | 37 | 33 |

Por tipo (no cero / cero), los que importan:

| Tipo | No cero / cero | Tipo | No cero / cero |
|---|---|---|---|
| 1 L Q d | 72 / 54 | 1 D d 1 | 48 / 9 |
| 1 L L e | 10 / 0 | 1 1 H L | 40 / 12 |
| 1 H Q u | 6 / 0 | 1 d d u | 24 / 18 |
| 1 D Q Q | 12 / 0 | D H L d | 12 / 6 |
| 1 D e u | 6 / 0 | E H Q d | 12 / 6 |
| 1 1 1 1 | 76 / 8 | **Q Q d u** | **0 / 30** |

**De dónde salen los ceros.**

* 88 de los 118 con dos T siguen una regla barata: ningún término de imagen 0 con polo simple sobre un campo E cierra el momento derecho. Se comprueba sin integrar.
* Unos 30 se cancelan entre hojas o imágenes. Exige las fases correctas.
* Los 33 con cuatro T se anulan nivel a nivel en la suma de red, en todas las imágenes. No tengo una explicación de simetría.
* No los explica una simetría abeliana que se hubiera pasado por alto: 148 de los 151 están en el retículo entero que generan los términos no nulos.

Kobayashi, Parameswaran, Ramos-Sánchez y Zavala (arXiv:1107.2137, solo leído el resumen) anuncian reglas de selección adicionales de este tipo. No he comprobado que sean las mismas.

## Quintos y sextos

* **0 T (392, exactos):** 176 cero. Los demás son Λ²·2^(n/6), con n = 0, −3, −6, −9, −12 o −15; 8 llevan además un factor 3/4. Tamaño 0,88 a 5,0; mediana 2,50.
* **2 T (534 clases, un monomio por clase, Monte Carlo):** 146 cero exacto, 76 compatibles con cero, 20 sin imagen convergente. El resto, 0,06 a 5,0; mediana 1,77. La forma 2^(n/6) no vale para todos.
* **4 T (1114 monomios):** sin calcular. Es un tercio de los quintos.
* **Sexto orden, muestra de términos neutros:** tamaños de 0,1 a 11, mediana entre 1,4 y 2. Es una muestra, no un barrido.

## Consecuencias: cuánto se equivocaban los sorteos

Ceros de órdenes 4 y 5 puestos en el cálculo anterior, con lo demás al azar (300 sorteos). Son medianas.

| Cantidad | Antes | Ahora |
|---|---|---|
| fondo, v = 0,1 | 0,0149 | 0,0092 |
| extraño, v = 0,1 | 0,0064 | 0,0016 |
| down, v = 0,1 | 1,4e-4 | 1,0e-4 |
| up y leptones cargados | — | sin cambio |
| τ/b, v = 0,1 / 0,2 / 0,3 | 0,020 / 0,086 / 0,157 | 0,032 / 0,117 / 0,223 |
| intercambio de tripletes QQQL (1/M_s), v = 0,1 / 0,2 / 0,3 | 9,5 / 4,5 / 3,1 | 11,6 / 5,8 / 3,8 |

* **Masas.** A un vev, la matriz Q d L pasa de 9 a 6 entradas; L L e conserva 6 y Q u H, 1. Con todos los vevs iguales, el cociente de coeficientes τ/b queda entre 1,0 y 2,8.
* **Protón.** El intercambio de tripletes empeora por un factor de unos 1,2. Los u d d de un vev con vevs pares desaparecen (de 4 a 0), pero el veredicto anterior no cambia.
* **F = 0.** En los conjuntos guardados, el número de ecuaciones de un solo término hasta grado 5 cambia como mucho en ±1. Los conjuntos sobreviven a esa cuenta, pero **las soluciones numéricas guardadas hay que resolverlas de nuevo**. Un coeficiente que ahora es cero puede haber sostenido una cancelación. No lo he hecho.

En la tabla, «ahora» usa los ceros exactos, no los valores exactos: los términos de grado 6 o más, y los no calculados de grado 5, siguen al azar.

## Coste de los órdenes 3 a 8

| Orden | Coste medido | Situación |
|---|---|---|
| 3 | segundos | exacto, todos |
| 4 | 164 s para los 563, con controles | exacto, todos |
| 5 | minutos | exacto con 0 T; ~1 % con 2 T; falta 4 T |
| 6 | 1 a 2 s por término | 0 y 2 T con error de varios %; ~30 % de los de 2 T sin imagen convergente; falta 4 y 6 T (24 % de los neutros) |
| 7 | ~1 s por término con 1e6 puntos | en 14 términos: 3 cero, 8 sin imagen convergente, 3 con error del 15 al 150 % |
| 8 | ~2 a 4 s por término | en 14 términos: 5 cero, 5 sin imagen convergente, 4 con error del 70 al 160 % |

A órdenes 7 y 8 más puntos no arreglan los términos sin imagen convergente: hace falta continuación analítica (KLT a N puntos). La regla barata de ceros sí se puede usar ya a cualquier orden.

## Estado de cada afirmación

* Fórmulas de los correladores y normalización: `symbolic`, con los controles de arriba.
* Cuárticos: `numerical`, 1,4e-6. La forma ±Λ·2^(n/6) es un ajuste a esa precisión (1e-4 en n), no una demostración. Lo mismo vale para los ceros por cancelación y con 4 T.
* Quintos: `numerical`, 1e-7 con 0 T y ~1 % con 2 T.
* Tabla de consecuencias: `numerical` sobre sorteos en parte aleatorios.
* «No hay crecimiento a orden alto»: `heuristic`; solo visto hasta orden 6 y con muestra.
* Nada de esto está revisado por un segundo código independiente.

## Límites

* Nivel árbol y punto racional. No hay correcciones de lazo, ni no perturbativas, ni dependencia de los módulos.
* Todo el detalle es del contenido 28. Otros contenidos necesitan su propia pasada.
* La fase del campo de giro en imagen 0 no está fijada en general: en el contenido 2 da signos relativos erróneos en los cuárticos con cuatro T. En el 28 los 4 afectados pasan el control gauge, salvo un signo común.
* El código supone un solo estado de giro (d = 1) y ningún oscilador izquierdo.
* Desde seis campos puede haber sutilezas de coordenadas normales de Kähler o de términos de contacto. No las he estudiado.
* Los 20 quintos sin imagen convergente están marcados con `null` en los datos: no son ceros.

## Propuestas de registro (solo propuestas)

* **R7230** (`numerical`): *All 563 quartic superpotential coefficients of a2cubed content 28 at the rational point: every non-zero one is ±Λ·2^(n/6), sizes 0.79 to 2.51.*
* **R7231** (`numerical`): *151 of the 563 allowed quartic monomials of content 28 vanish, including all 30 QQdu terms.*
* **R7232** (`symbolic`): *Normalisation W₄ = g_st² √α′ I/2π for a2cubed fields, fixed by gauge exchange.*
* **R7233** (`numerical`): *Five-point coefficients of content 28 with zero twist fields (exact) and two twist fields (Monte Carlo, one per class); four twist fields open.*
* **R7234** (`numerical`): *With the exact zeros at orders 4 and 5, content 28 has smaller bottom and strange masses, larger tau/bottom and slightly larger triplet exchange; no earlier exclusion is lifted.*

R7235 a R7239 quedan sin usar.

## Siguiente paso exacto

0. Fijar la fase del campo de giro en imagen 0 (con los cúbicos T T E o con la identidad gauge) hasta que el contenido 2 pase el control.
1. Resolver de nuevo F = 0 en los conjuntos guardados del contenido 28 con `higher_couplings_28.json` y `higher_couplings_28_five.json`.
2. Escribir el correlador de 4 T con un E añadido (completa el orden 5).
3. Pasar la regla barata de ceros por los términos de grado 6 a 8 antes de volver a sortear.
4. Una segunda comprobación con código distinto de los 30 ceros Q Q d u.

## Cómo repetirlo

Desde la raíz, con `PYTHONPATH=src:agents/opus-5.5-high/scripts` y `S=agents/opus-5.5-high/scripts`:

```
python $S/higher_couplings_run.py fields 28 /tmp/f28.pkl
python $S/higher_couplings_run.py quartic /tmp/f28.pkl agents/opus-5.5-high/data/higher_couplings_28.json
python $S/higher_couplings_run.py quintic /tmp/f28.pkl agents/opus-5.5-high/data/higher_couplings_28_five.json
python $S/higher_couplings_exchange.py /tmp/f28.pkl 100
```

Funciones reutilizables: `Amplitude.cubic` y `Amplitude.quartic`, `FourTwist` (en `higher_couplings_amplitude.py`), `Five.amplitude` (en `higher_couplings_five.py`) y, para N puntos con 0 o 2 T, `amplitude` y `best` (en `higher_couplings_mc.py`).

**Bibliografía, solo páginas de resumen abiertas:** arXiv:0711.4894, 1107.2137, 1301.2322, hep-th/9110060, hep-th/0404134. Las fórmulas de aquí se derivaron y comprobaron aparte; no se han cotejado con esos artículos.

# Criterios, escritos antes de calcular

**1. Montaje.** La derecha está en el punto SU(3)³: los giros de orden 3 son desplazamientos, la única torsión que queda es la involución N (7 direcciones izquierdas y 2 derechas invertidas), con un solo punto fijo (d = 1).
Un campo es E (exponencial, sumada con su imagen por N) o T (campo de giro de orden 2 por exponencial). Hacen falta:
* correladores con 0 T: productos de potencias; con 2 T: productos de potencias en la cubierta doble z = w²; con 4 T: suma de red sobre un toro. El campo en imagen 0 sale de T_F, que aquí es suma de exponenciales;
* cociclos de la red covariante completa y el levantamiento de N. *Pasa* si la red generada es unimodular, si las fases de N son compatibles con todos los estados físicos E y T, y si el álgebra en el sector T tiene solución única.
Si algo de esto no cierra, se dice cuál y se para.

**2. Controles antes de afirmar nada.**
* (a) Los cúbicos salen iguales a los 217 publicados en módulo. La amplitud ψψ̄φφ̄ da el intercambio de vector con g de nivel 1 y el de un campo con el cuadrado del cúbico, con la misma constante K.
* (b) Límite de momento cero independiente de la dirección en (s, t). Si hay polo o dependencia, se resta el intercambio sin masa y se dice.
* (c) Términos permitidos por `a2cubed_rules.py` / `a2cubed_28_challenge_rules.py`: 563 monomios. Todo término prohibido da cero sin mirar la integral; cada permitido que dé cero se anota como hallazgo.
* (d) El resultado no cambia al elegir qué campo lleva la imagen 0 ni cuál se integra (tolerancia 1e-8 en las integrales de potencias, 1e-5 en las del toro).
* (e) Los monomios unidos por el grupo gauge siguen Clebsch–Gordan en módulo.
Un fallo de (a), (d) o (e) para el trabajo hasta entenderlo.

**3. Resultado.** Los 563 coeficientes del contenido 28, con W = g_st² √α′ λ φ₁φ₂φ₃φ₄, λ = I/2π. Distribución de |λ| por clases de multipletes: mediana, extremos, ceros, valores repetidos. «De orden uno» si al menos el 68 % cae entre 1/3 y 3.

**4. Consecuencia.** Comparar con los sorteos de módulo 0,5 a 1,5 y 0,5 a 2 en unidades de 1/√α′, y decir en qué factor cambian los términos de un vev. Coste de los órdenes 3 a 8 estimado con tiempos medidos.
