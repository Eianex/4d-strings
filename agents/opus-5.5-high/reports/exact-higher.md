# Coeficientes exactos de grado 5 y superior (clase A₂³, B565D9970A05 clase 18)

> **Nota de integración (26 de diciembre de 2026).** La rejilla Λ^(k−3)·2^(n/6)·3^j no es una regla general: hay valores exactos de grado 5 fuera (R7971). `exact_higher_masters.canonical` pierde un signo y 18 ceros de tensores no están establecidos (R7978). Ver `coefficient-rule.md`.

Tarea `exact-higher`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7620 a R7629 (solo propuestas). Sin PR. Un solo código y un solo autor, salvo la tabla sin la regla I, cuyas cuentas coinciden con las del segundo código (`local-b565-second`, R7700-R7708). Los criterios, subidos antes de calcular (75e540a3), están al final sin cambios; las desviaciones, en §6.

## Resultado

**Lo que falla va primero. (1) Con la W completa (sin la regla I, que quitaba invariantes ocultos verdaderos) el mejor punto certificado sigue siendo un cero, pero pierde lo que lo hacía el mejor: μ sube de 10⁸ a 1,5 a 1,9·10¹¹ GeV y en dos de los tres sorteos de W el H_u ligero deja de ser el del top (y_t cae a 10⁻⁸). Pasa seguro 3 de 12 puntos, no 6. (2) Los coeficientes calculados de grado 5 y 6 no reducen la dependencia del sorteo: casi todo lo que decide las masas está en grado 8 o más, que sigue al azar (26 894 de 27 095 monomios de W). (3) La regla simple del exponente n no existe.**

**Lo que sale bien. (4) El signo de los cuárticos con cuatro campos de giro queda fijado por el polo del vector sin masa (c = +1, 1e-15). (5) Los coeficientes son sumas cortas de pocas «integrales maestras» con pesos que da la red; los 1126 valores exactos caen en signo · Λ^(k−3) · 2^(n/6) · 3^j. (6) De la clase 18: grado 5 entero (10 de W, 124 de 188 de masas) y 96 + 12 de los 122 monomios de grado 6 de W. (7) El vacío de grado 10 sigue siendo un cero de la W completa en los tres sorteos (V ≤ 5·10⁻⁶¹), con y_t = 0,79 y sus números casi intactos.** *Numerical; búsqueda ninguna.*

| pregunta del encargo | respuesta | estado |
|---|---|---|
| signo de cuatro T | **fijado**, c = +1 en E y T, cuatro contenidos; contenido 2: 20 de 20 por integración directa | numerical sobre derivación symbolic |
| conjetura signo · Λ^(k−3) · 2^(n/6) | falsa como estaba («r = 1»: 49 cuárticos llevan 1/3); con 3^j, 1126 de 1126 | numerical; demostrada solo para cuárticos sin T |
| regla de ceros ampliada | ningún cero falso (37 de 37 a cinco campos); no ve 139 de 176 | numerical |
| tabla sin la regla I | W por grado 21, 62, 10, 248, 732, 2752, 6405, 23 382; marcados en invariante verdadero 6, 6, 24, 468, 1740: **igual que el segundo código** | numerical, dos códigos |
| coeficientes de grado 5 y 6 | W: 8 exactos, 98 Monte Carlo, 12 fijados por la simetría oculta, 30 ceros, 14 al azar; masas: 10 exactos, 1066 Monte Carlo, 138 ceros, 820 al azar | numerical |
| vacío de grado 10 en la W completa | cero en 3 de 3 sorteos, V 4·10⁻⁶³ a 5·10⁻⁶¹, 66 campos, 24 de 24 | numerical, 113 bits |
| mejor punto en la W completa | cero en 3 de 3 (V ≤ 3·10⁻⁶⁵), pero **3 de 12 seguros**; top perdido en 2 de 3 sorteos | numerical |
| números elegidos contra reproducidos | mejor punto: 40 elegidos contra 3 de 12 (antes 6); vacío: 40 contra 3 a 4 de 12 | cuenta |

## 1. El signo de los cuárticos con cuatro campos de giro: cerrado

`exact_higher_exchange.py`, `exact_higher_direct.py`. Datos: `data/exact_higher_exchange_{e16b,2,28,b565}.json`, `data/exact_higher_direct_2.json`.

**Qué faltaba.** La identidad gauge no ve un signo común a todos los cuárticos de cuatro T de un contenido. Ese signo lo fija un polo: en la amplitud ψ_i ψ̄_i φ_j φ̄_j (dos campos quirales y sus conjugados), cuando φ̄_j se acerca a φ_j se intercambia el vector sin masa y el residuo tiene que ser el producto de cargas Q_i·Q_j, con su signo.

**Cómo se hizo.** Misma costura de `twist_phase.Four.blocks`, sin tocarla, con otros cuatro estados:
* bosón conjugado: el ket |K0 − a> con la fase que hace +1 su función de dos puntos con |a> (para T, −κ(K0 − a));
* fermión conjugado: la supercarga de la otra quiralidad actuando por la izquierda sobre ese ket; bosón conjugado en imagen 0: su parte k·ψ, un operador de la red por la izquierda;
* las mismas tres definiciones para los campos E, donde la amplitud es un producto de cociclos y funciones Gamma (el cálculo de `higher_couplings_exchange.py`, pero sin el signo libre que aquel absorbía).
El residuo se lee del coeficiente de |x|⁻² del canal cosido, sin integrar: los vectores de Cartan pares bajo N dan −(b·c) por la fase del nivel más bajo de la suma de red; las raíces impares bajo N darían un término más (aquí vale cero en todos los pares).

| contenido | pares E (Q·Q > 0, < 0; i = j) | mayor \|R/Q·Q − 1\| en E | pares T (con Q·Q ≠ 0; > 0, < 0; i = j) | mayor \|R − Q·Q\|, bosones cosidos | fermiones cosidos | con ρ + 1/2 |
|---|---|---|---|---|---|---|
| E16B8B00F3E2 | 40 (28, 12; 13) | 5e-9 | 60 (60; 47, 13; 20) | 4e-16 | 4e-16 | R = −Q·Q en los 6 probados |
| contenido 2 | 40 (24, 16; 13) | 5e-9 | 60 (46; 36, 10; 20) | 3e-16 | 3e-16 | R = −Q·Q |
| contenido 28 | 40 (30, 10; 13) | 5e-9 | 60 (60; 46, 14; 20) | 1e-15 | 1e-15 | R = −Q·Q |
| B565D9970A05 | 40 (28, 12; 13) | 3e-9 | 55 sin estados con oscilador (48; 38, 10; 16) | 9e-16 | 9e-16 | R = −Q·Q |

* **La constante es la misma, c = +1, para campos E y T**, con cargas de los dos signos y con i = j (donde el signo es el de una norma). Poner el par de fermiones en el canal cosido en vez del de bosones da lo mismo.
* **La prueba ve lo que tiene que ver:** cambiar la constante bosónica ρ de κ en 1/2 (el signo común que quedaba abierto) cambia el signo del residuo en todos los pares T probados.
* κ(a) = κ(K0 − a) en todos los estados (la forma es simétrica sobre los bosones).
* **Convenciones probadas: una**, la escrita en los criterios antes de calcular; no se ajustó ningún signo. La primera ejecución ya dio c = +1 en E y en T.
* En B565D9970A05, 5 de los 60 pares llevan uno de los cuatro estados de giro con oscilador (28 a 31): su exponente principal es −1 y no −2, el método no los trata (límite ya conocido) y no cuentan.

**Contenido 2 por integración directa.** Los 20 monomios no nulos con cuatro T, un reparto de imágenes cada uno (307 s): **20 de 20 coinciden con la ruta algebraica**, mayor diferencia relativa 4,2e-6; desajuste de cruce ≤ 6e-6 y cociente de canales menos 1 ≤ 4e-6. Con esto los 5 signos que la identidad gauge no veía en ese contenido quedan comprobados por cálculo directo, y el signo común, por el residuo.

**Veredicto (criterios de la sección 1): «fijado».** (i), (ii) y (iii) pasan en E16B8B00F3E2 y además en los contenidos 2, 28 y B565D9970A05. *Numerical* (1e-15 los pares T, 5e-9 los E), sobre una derivación *symbolic*.
Lo que queda fuera: los estados de giro con oscilador, y que la igualdad de la constante entre E y T descansa en usar la misma definición de conjugado en las dos fórmulas (no hay una tercera fórmula que las cruce: los pares mixtos E-T no se montaron).

## 2. La forma general de los coeficientes

`exact_higher_structure.py`, `exact_higher_masters.py`. Datos: `data/exact_higher_structure.json`, `data/exact_higher_masters.json`, `data/exact_higher_b565_six_masters.json`.

### 2.1 La idea, sin integrales

Un coeficiente de k campos es una suma finita de piezas:

    μ = (2π)^−(k−3) · Σ_piezas  w_p · J(e_p)

* **w_p (datos de la red, sin integrar):** un signo de cociclo, un factor 1/√2 por cada campo E que N mueve (el campo es la suma de un exponencial y su imagen), un 1/√3 por cada campo en imagen 0 (el peso de cada raíz de T_F) y, con campos de giro, 2 elevado a menos la norma impar.
* **e_p:** los exponentes de la pieza, que son productos escalares de momentos, todos múltiplos de 1/3.
* **J(e):** la integral de campo libre con esos exponentes. Como los exponentes salen de una lista corta, **hay pocas J distintas: las llamo integrales maestras.** Se calculan una vez y sirven para todos los monomios.

De ahí salen las tres cosas que se veían en los datos:
* **Λ** es la maestra más sencilla: ∫ d²z |z|^(−4/3) |1 − z|^(−4/3) = π Γ(1/3)³/Γ(2/3)³ = 2√3 π Λ.
* **Las potencias de 2** vienen de los pesos: 2^(−1/2) por campo movido (n baja de 3 en 3) y 2^(−norma impar) con campos de giro (de ahí los sextos).
* **Los ceros** tienen tres orígenes distintos: ninguna pieza cierra el momento (la regla barata); los signos de las piezas con la misma maestra se cancelan (se ve en la red, sin integrar, y la regla barata no lo ve); o se cancelan maestras distintas o una maestra vale cero (hace falta una identidad entre integrales).

### 2.2 Cuárticos sin campos de giro: demostrado y en aritmética exacta

Cada pieza es π Γ(1 + a) Γ(1 + b) Γ(−1 − ā − b̄) / [Γ(−ā) Γ(−b̄) Γ(a + b + 2)]. Si los tres argumentos de arriba son ≡ 1/3 (mod 1), cada Gamma es Γ(1/3) o Γ(2/3) por un racional y la pieza vale 2√3 π Λ por un racional ρ. Entonces

    λ = Λ · √3 · Σ_p w_p ρ_p            (exacto)

| contenido | cuárticos sin T | piezas, todas de la clase Γ(1/3)³/Γ(2/3)³ | maestras (exponentes; ρ) | mayor diferencia con las funciones Gamma | (λ/Λ)² |
|---|---|---|---|---|---|
| E16B8B00F3E2 | 115 | 115 | 5; ρ = 1, 1/2, 1/2, 1/2, −1/2 | 1,6e-10 | 1, 1/2, 1/4, 1/8, 1/16 |
| B565D9970A05 | 151 | 151 | 3; ρ = 1, 1/2, −1/2 | 1,6e-10 | 1, 1/4 |
| contenido 28 | 71 | 71 | 3; ρ = 1, 1/2, −1/2 | 1,6e-10 | 1, 1/2, 1/4, 1/8 |
| contenido 2 | 190 | 230 | 3; ρ = 1, 1/2, −1/2 | 1,6e-10 | 1/2, 1/4, 0 (31 por cancelación de signos) |

* En los 527 monomios, **|λ| = Λ · N · 2^(−m/2)**, con m el número de campos movidos por N y N = |suma de signos de las combinaciones que cierran, cada una con su ρ| ∈ {0, 1, 2, 4}. Es decir **n = 6 log₂ N − 3m, y el signo, salen de la red sin integrar.** n es siempre múltiplo de 3.
* Estado: *symbolic* la fórmula; que todas las piezas sean de esa clase está comprobado pieza a pieza en los cuatro contenidos (527 monomios, 567 piezas), no demostrado en general.

### 2.3 La conjetura contra todos los valores exactos

Forma probada: (signo) · Λ^(k−3) · 2^(n/6) · 3^j, n entero.

| conjunto | valores no nulos | en la rejilla | fuera | j que aparecen | n |
|---|---|---|---|---|---|
| cuárticos E16B8B00F3E2 (0 y 2 T) | 367 | 367 | 0 | 0 | −12 a 2 |
| cuárticos B565D9970A05 (0 y 2 T) | 493 | 493 | 0 | 0 (444) y **−1 (49)** | −6 a 1 |
| cuárticos con cuatro T, tres contenidos | 8 + 4 + 20 | todos | 0 | 0 | −5; −5; −11 y −8 |
| cinco campos sin T, contenido 28 | 216 | 216 | 0 | 0 (208) y +1 (8, los «3/4») | −15 a 0, múltiplos de 3 |
| cinco campos sin T, B565D9970A05 (nuevo, fuera de muestra) | 18 | 18 | 0 | 0 | −12 |

* **La conjetura tal como estaba escrita en los criterios («r = 1 a grado 4») es falsa:** 49 cuárticos de B565D9970A05 valen Λ · 2^(n/6) / 3. **Con el factor 3^j, j ∈ {−1, 0, 1}, no falla ningún valor exacto: 1126 de 1126** (más los 1143 de los contenidos 28 y 2, guardados ya como signo y n por el autor anterior).
* El valor −1,417 de cuatro T y un E (twist-phase, error 3e-4) **no** está en la rejilla: |μ|/Λ² = 0,2836, y 2^(−11/6) = 0,2806. Con campos de giro a cinco puntos la forma simple no vale en general; puede ser una suma corta.
* Monte Carlo (no prueba, solo estadística): de 116 términos de cinco campos con dos T de B565D9970A05 con error mediano de 0,04 en n, 108 caen a menos de 2 sigmas de 2^(n/6) (por azar caerían unos 18).

### 2.4 Cinco y seis campos sin campos de giro

| | monomios | maestras | qué valen las maestras | qué valen los coeficientes |
|---|---|---|---|---|
| cinco, contenido 28 | 392 | 44 | **la mayoría no son racionales por Λ²** (0,4868…, 0,6628…, 1,0132…); vienen en parejas que suman ±9/2 (en unidades (2π)² Λ²/3) | **todos** Λ² · N · 2^(−m/2), N ∈ {0, 1, 2, 3, 4} |
| cinco, B565D9970A05 | 18 | 1 | 9/4 | Λ²/4 |
| seis, B565D9970A05 (W y tensores) | 958 | 63 (39 convergen) | las 39: múltiplos de 9/2 en unidades Λ³/(3√3), dentro de 1,5 sigmas (error 0,3 a 1 % del paso), o parejas que suman uno | Λ³ · N/6 · 2^(−m/2), N ∈ {0, 1, 2, 3, 6}; 18 monomios dan 0,065 ± 0,002 por Λ³ (1/16 o 1/15, sin decidir) |

* A cinco campos (forma cerrada, 30 cifras): los 176 ceros del contenido 28 son 4 sin ninguna pieza que cierre, 109 con los signos cancelados maestra a maestra (los dos se ven en la red) y 63 por cancelación entre maestras distintas.
* **Regla barata de ceros con campos E, primer control con integración:** sobre esos 392, la regla anula 37, los 37 son ceros exactos, **ningún cero falso**; no ve 139 (tiene un tope de 40 repartos y no mira signos).
* A seis campos las maestras son Monte Carlo (8 millones de puntos, dos semillas). **24 de las 63 no convergen** en el reparto de imágenes elegido: sus monomios quedan sin valor.
* Estado: *numerical*. Que cada coeficiente sea racional por Λ^(k−3) 2^(−m/2) aunque sus maestras no lo sean es un hecho observado en 410 monomios de cinco campos; no lo he demostrado. Son identidades entre valores de ₃F₂(1).

### 2.5 Lo que no sale

* **Fórmula de n con datos simples de la red** (número de T, campos movidos, norma impar), ajustada en la mitad de los monomios y probada en la otra: **falla.** Sin T acierta 0 de 57 (E16B8B00F3E2) y 10 de 75 (B565D9970A05); con dos T, 83 de 122 y 19 de 146. No es una regla. Lo que sí da n sin integrar es la suma de signos de 2.2, no una cuenta de campos.
* **Dos campos de giro:** los cuárticos están todos en la rejilla (tabla de 2.3), pero no he escrito la demostración. La integral en la cubierta es una Beta por ₂F₁(−1), que se reduce a funciones Gamma de sextos por la fórmula de Kummer cuando los exponentes de (1 − w) y (1 + w) coinciden. *Heuristic.*
* **Factorización:** una amplitud de campos todos quirales no tiene polo sin masa a momento cero, así que los polos sin masa no fijan nada. Los polos masivos la fijarían solo sumando torres infinitas, que es lo que hace la integral. Lo que sí fija coeficientes sin calcularlos es la simetría gauge oculta (sección 3). *Heuristic.*
* Seis campos de giro (género 2): no tocado.

## 3. La tabla de la clase 18, rehecha sin la regla I, y sus coeficientes

`exact_higher_table.py`, `exact_higher_b565.py`, `exact_higher_masters.py`, `exact_higher_apply.py`. Datos: `data/exact_higher_table_complete.json`, `…_table_complete_values.json`, `…_b565_five.json`, `…_b565_six_masters.json`, `…_b565_six_two.json`, `…_b565_six_new.json`.

### 3.1 La corrección del segundo código, comprobada

La regla I de `a2cubed_51_check_rules.py` (líneas 112 a 117) dice: «si a lo largo de una raíz oculta un solo multiplete lleva más de la mitad del espín, no hay singlete». Es falso cuando un multiplete solo forma un singlete; aquí, el determinante del bidoblete oculto (40, 0…3). No he editado ese archivo: `exact_higher_table.py raw` apaga la regla al ejecutar y anota qué términos habría quitado.

| | segundo código | aquí | ¿igual? |
|---|---|---|---|
| monomios de W por grado, 3 a 10, sin la regla I | 21, 62, 10, 248, 732, 2752, 6405, 23 382 | los mismos | sí |
| marcados por la regla I que están en un invariante verdadero, grado 6 a 10 | 6, 6, 24, 468, 1740 | 6, 6, 24, 468, 1740 | sí |
| monomios en el soporte de un invariante, con los ceros de b565-descent | 21, 62, 10, 152, 166, 2370, 5935, 18 409 | los mismos (grado 6: 122 tras quitar además 30 ceros de esta tarea) | sí |
| ejemplo de grado 6: (2,0)(61,0) × [(6,a)(82,b)] × [(40,0)(40,3), (40,1)(40,2)] | un invariante, coeficientes ±1/√6 | los seis están; **su coeficiente calculado: \|μ\| = 11,171 ± 0,068 en los seis (Λ³ = 11,168), signos +, +, −, −, +, +** | sí, y ahora con valor |
| términos de masa y Yukawa nuevos | 4524 | 4226 puestos (los tensores con patas de carga oculta conservan la regla I: 8375 términos marcados quedan fuera) | **no**: 298 de diferencia sin resolver, véase límites |

* Tabla completa: 165 717 términos (179 720 sin la regla I; 23 283 marcados, de los que entran 2244 de W y 4226 de tensores; 1735 ceros de b565-descent aplicados por monomio).
* Los términos marcados de W que no están en ningún invariante (4545) se dejan en la tabla: la proyección sobre los invariantes los anula, como hace el potencial.
* Regla barata de ceros sobre las filas nuevas hasta grado 8: 666 miradas, ningún cero; 64 sin mirar (cuatro T o tiempo).

### 3.2 Grado 5

| | monomios | exactos (forma cerrada, dos ordenaciones) | Monte Carlo (dos T) | sin valor |
|---|---|---|---|---|
| W | 10 | 8: ±1,2490974 = ±Λ²/4, dispersión 5e-11 | 2: 5,6196 ± 0,0083 (≈ 9/8 Λ²) | 0 |
| masas, Yukawas, protón, neutrinos | 188 filas | 10 | 114 (error mediano 0,4 %, máximo 1 %) | 64 filas (57 monomios sin reparto de imágenes convergente) |

* **Control gauge:** los 10 coeficientes de W cumplen la invariancia oculta a 9e-16 sin tocarlos (tres bloques). Es una prueba de signo y de normalización que el cálculo no conocía.
* La regla de ceros no anula ninguno, y ninguno es cero.

### 3.3 Grado 6

| | monomios | con valor | ceros | sin valor |
|---|---|---|---|---|
| W sin T (maestras, 8·10⁶ puntos, dos semillas) | 108 + 6 nuevos | 84 + 6: Λ³ · {1, 1/2, 1/3, 1/6} | 12 (cancelación entre maestras, \|valor\| + 3e < 0,05) | 12 (maestras que no convergen) |
| W con dos T | 52 monomios en la lista (26 filas de la tabla) | 12 monomios, 6 filas: \|μ\| ≈ 6,27 ≈ 9/16 Λ³ | 36 monomios, 18 filas (los signos de piezas con iguales exponentes se cancelan exactamente) | 4 monomios, 2 filas |
| W con cuatro T | 12 filas antiguas + 6 nuevas | 0 | – | 18: el método no llega (las 6 nuevas caen fuera de todo invariante) |
| tensores | 1846 | 952 | 138 | 756 |

* **La simetría oculta fija 12 de los 26 que quedaban sin valor en W:** están en el mismo invariante que uno calculado. Quedan 14 al azar en grado 6.
* Desajuste de los 96 valores Monte Carlo de W con la invariancia oculta: 0,0033 como máximo, dentro de su error. No se han redondeado a los racionales (decisión: el redondeo no estaba en los criterios).
* Los 60 cuárticos de la tabla recalculados con la misma amplitud coinciden a 4,6e-9: mismas convenciones.

### 3.4 Cuenta de los monomios de W

W completa, monomios en el soporte de algún invariante oculto: **27 095** (21, 62, 10, 122, 166, 2370, 5935, 18 409). La cuenta de 23 321 de b565-descent era de la W incompleta.

| | número | grados |
|---|---|---|
| exactos | 91 | 21 cúbicos, 62 cuárticos, 8 de grado 5 |
| exactos hasta error (Monte Carlo < 10 %; aquí ≤ 1 %) | 98 | 2 de grado 5, 96 de grado 6 |
| fijados por la simetría oculta a partir de los anteriores | 12 | grado 6 |
| cero por la regla barata (b565-descent) | 830 | grados 6 a 8; fuera de los 27 095 |
| cero por integración o por cancelación de signos (nuevo) | 30 filas | grado 6; fuera de los 27 095 |
| «estructuralmente determinados» por la regla de n | 0 | la regla no pasó su prueba (§2.5) |
| **al azar** | **26 894** | 14 de grado 6 y todo el grado 7 a 10 |

Conocidos: 201 de 27 095 (0,7 %); antes 83 de 23 321.

## 4. Reevaluación, sin búsqueda nueva

`exact_higher_apply.py carry`, `exact_higher_compare.py`. Datos: `data/exact_higher_carried_{incomplete,complete}.jsonl`, `data/exact_higher_compare_{incomplete,complete}_table.json`. A = mejor punto de b565-descent; B = vacío de grado 10. Sorteos 2000, 2001, 2002 de lo que sigue al azar; los coeficientes al azar que ya existían conservan su valor del sorteo y los monomios nuevos toman el del mismo sorteo. Certificado en 113 bits; seis sorteos de masas (100 a 105).

### 4.1 ¿Siguen siendo ceros?

| | tabla antigua + coeficientes calculados | **tabla completa + coeficientes calculados** |
|---|---|---|
| A, tres sorteos | ceros, V 3·10⁻⁶⁸ a 1·10⁻⁶⁴ | **ceros, V 7·10⁻⁶⁸, 3·10⁻⁶⁵, 3·10⁻⁶⁷**; F relativo ≤ 1e-30 |
| B, tres sorteos | ceros, V ≤ 7·10⁻⁵⁹ | **ceros, V 4·10⁻⁶³, 5·10⁻⁶¹, 2·10⁻⁶²**; F relativo ≤ 9e-25 |
| campos encendidos, generadores ocultos rotos | 66, 24 de 24 | 66, 24 de 24 |
| mayor cambio de log₁₀\|vev\| | A: 3,6; 2,2; 2,3. B: 0,9; 1,8; 0,3 | A: 3,6; 1,9; 2,4. B: 0,6; 1,8; 0,4 |
| mayor vev | A 0,52; B 0,23 | A 0,52; B 0,23 |

Los seis puntos se siguen por homotopía en once pasos sin apagar ningún campo. **El gradiente de 10⁻⁷ que vio el segundo código se absorbe moviendo los vevs: el cero existe.** En A algún vev pequeño cambia hasta 3,6 décadas: es el mismo cero seguido, no el mismo punto.

### 4.2 Los doce puntos (mediana de seis sorteos de masas; tres sorteos de W)

| cantidad | A antes (tabla antigua, al azar) | A, tabla antigua + calculados | **A, W completa** | B antes | **B, W completa** |
|---|---|---|---|---|---|
| 2. μ (GeV) | 1,1 a 1,4·10⁸ ✔ | 4·10⁸ a 5·10⁹ ✔ | **1,4 a 1,9·10¹¹ ✘ (roza)** | 6·10³ a 4·10⁴ ✔ | 4·10³ a 9·10³ ✔ |
| 3. peso del H_u del top | 1,00 ✔ | 1,00 ✔ | **1,00; 0; 0** (fracción de sorteos de masas que pasa: 0,67; 0; 0,33) | 1,00 ✔ | 1,00 ✔ |
| y_t | 0,73 | 0,80 | **0,78; 3·10⁻⁹; 3·10⁻⁸** | 0,79 | 0,79 |
| 4 a 6. pares con masa | ✔ | ✔ | ✔ | ✔ en 4 y 5; el 6 (L y triplete) en 2 a 4 de 6 | ✔ en 5, casi siempre en 4; el 6 pasa en 1 de 6 |
| 7. fuerzas | 1,25 a 1,31 ✘ | 1,23 a 1,37 ✘ | 1,22 a 1,39 ✘ | 2,9 a 3,1 ✘ | 3,0 ✘ |
| 8. protón dim 5, log m_S | 10,3 a 10,6 | 10,8 a 12,0 | 10,7 a 12,7 | 9,5 a 9,9 | 9,5 a 10,4 |
| 9. protón dim 6, décadas sobre el límite | 2,1; 4,4; 6,0 | 6,6; 12,0; 11,5 | 7,6; 12,6; 10,0 ✘ | 18,5 | 20,0 ✘ |
| 10. log up/top; charm/top | −5,95; 0,15 | −5,3; 0,67 | −5,7 a −5,9; 0,66; 0,52; 0,025 | −13,9; 0,010 | −14,3; 0,045 |
| 11. log bottom/top | −1,0; −0,7; −1,3 | −1,1; −3,0; −2,9 | −0,7; sin sentido en los otros dos (no hay top) | −4,1 a −3,0 | −5,0 a −4,1 |
| 12. log tau/bottom | 0,2 a 0,3 | 0,5 a 1,3 | 0,05; −1,9; −2,0 | −0,15 a 0,66 | 0,8 a 1,6 |
| 13. log ν (eV) | −2,9 a −2,1 | −4,4 a −3,3 | −2,8 a −1,4 | 4,8 a 5,9 | 2,0 a 2,5 |
| **puntos que pasan en todos los sorteos** | **6** (2 a 6 y 12) | 5 (2 a 6) | **3** (4, 5, 6) | 3 a 4 | 3 a 4 (2, 3, 5 y casi siempre 4) |

* **El mejor punto deja de serlo.** En la W completa los términos de masa nuevos del par de Higgs (determinante del bidoblete por lo demás) dan μ ≈ 10¹¹ GeV, siete veces más que la estimación del segundo código en el punto sin resolver (2·10¹⁰). Con esa matriz, cuál es el H_u ligero depende del sorteo: en dos de tres ya no es el que se acopla al top.
* **El vacío de grado 10 es robusto:** y_t, μ, el peso del top, las fuerzas y el protón no se mueven más que entre sorteos. No mejora en nada de lo que fallaba (fuerzas 3,0; protón de dimensión 6; up/top 10⁻¹⁴).
* **Dependencia del sorteo (criterio: «mejora» si el rango entre sorteos de W baja a menos de la mitad).** En A no mejora ninguna cantidad; empeoran dimensión 6 (3,8 → 5,0 décadas), bottom/top y charm/top (0,01 → 1,4). En B mejoran μ (0,82 → 0,30), el neutrino (1,1 → 0,5) y el par más ligero (0,20 → 0,06); empeora el protón de dimensión 5 (0,40 → 0,98); el resto no cambia. Con tres sorteos es una indicación. La razón: lo calculado es grado 5 y 6, y en estos puntos las masas ligeras y el protón vienen de grado 8 a 10.
* **Elegidos contra reproducidos.** A: 40 números reales elegidos (los 20 módulos complejos), 3 de 12 umbrales seguros (antes 6); con octete y triplete elegidos, 42 contra 3 a 5. B: 40 contra 3 a 4 de 12. Ninguno se aparta por ello.

### 4.3 Qué números de los informes anteriores cambian

| informe | número | qué pasa |
|---|---|---|
| b565-descent | «23 321 monomios de W, 23 238 al azar» | W completa: 27 095 en el soporte, 26 894 al azar |
| b565-descent | mejor punto: 6 de 12 seguros, μ = 1,4·10⁸, charm/top 0,13 a 0,15, protón dim 6 a 2 a 6 décadas | 3 de 12; μ 1,4 a 1,9·10¹¹; charm/top 0,66, 0,52, 0,025; 7,6 a 12,6 décadas; top perdido en 2 de 3 sorteos |
| b565-descent | «40 elegidos contra 6 de 12» | 40 contra 3 de 12 |
| b565-descent | 64 direcciones planas, 20 módulos, rangos 7 de 7 y 5 de 5 | **no recalculado** en la W completa; pendiente |
| b565-descent | 830 ceros de W, 905 de tensores | se mantienen (aplicados por monomio); ninguna fila nueva hasta grado 8 es cero por la regla |
| b565-degree9 | vacío hasta grado 10, V < 10⁻⁵⁶, top y todos los pares con masa | **se mantiene** en la W completa (V ≤ 5·10⁻⁶¹, tres sorteos); μ 4 a 9·10³ |
| b565-degree9 | 3595 monomios hasta grado 8; ecuación producto de grado 9; «ninguna ecuación de un solo término» | las cuentas suben (grado 6 a 8: +6, +6, +24; grado 9: +492 en el soporte); la ecuación de (12, 0) y el control de obstrucción **no recalculados** |
| b565-degree9 | 9 ceros a grado 9, 8 de 9 a grado 10, 7 directos | de esos 34 ceros solo se ha llevado uno (B); los demás, sin comprobar |
| b565-top-rule | los dos vacíos de grado 8 (V 10⁻⁶⁰) | calculados sobre la tabla incompleta; a grado ≤ 8 entran 36 monomios nuevos de W (3 invariantes); sin recalcular, aunque B desciende de 18/1 y aguanta |
| b565-top-rule | techo de las 25 clases, «el Q del top no tiene masa hasta seis vevs en las clases 0 a 20», prueba entera barata | hechos con la regla I: **hay que repetirlos**; no lo he hecho |
| todos | cualquier tabla hecha con `a2cubed_51_check_rules.py` en un contenido con un multiplete que solo forme singlete | misma falta; no he revisado otros contenidos |

## 5. Estado de cada afirmación

| afirmación | estado | evidencia |
|---|---|---|
| c = +1 en el residuo del vector sin masa, campos E y T, cuatro contenidos | numerical (1e-15 T, 5e-9 E) | `exact_higher_exchange.py` |
| contenido 2: 20 de 20 cuárticos de cuatro T por integración directa | numerical (4e-6) | `exact_higher_direct.py` |
| cuárticos sin T: λ = Λ√3 Σ w ρ | symbolic; clase de las piezas comprobada en 567 piezas | `exact_higher_masters.py four` |
| rejilla signo · Λ^(k−3) · 2^(n/6) · 3^j | numerical, 1126 de 1126; no demostrada con T ni a cinco campos | `exact_higher_structure.py grid` |
| regla de ceros sin ceros falsos a cinco campos | numerical, 37 de 37 | `exact_higher_structure.py rule` |
| tabla sin regla I, cuentas | numerical, dos códigos | `exact_higher_table.py` |
| coeficientes de grado 5 (exactos) | numerical, 30 cifras, control gauge 9e-16 | `exact_higher_b565.py five` |
| coeficientes de grado 6 y de dos T | numerical, Monte Carlo, error ≤ 1 % | `exact_higher_b565.py six`, `exact_higher_masters.py six` |
| los seis puntos son ceros de la W completa | numerical, 113 bits, V < 10⁻⁶⁰ | `exact_higher_apply.py carry` |
| identificación de los racionales (1/2, 1/3, 1/6, 9/16…) | heuristic: cocientes dentro de 1,5 sigmas | – |

## 6. Desviaciones de los criterios y límites

**Desviaciones.**
1. La tabla de los criterios (`z18.pkl`) resultó incompleta; por indicación del coordinador se rehizo sin la regla I y la reevaluación se da en las dos.
2. La conjetura «r = 1 a grado 4» de los criterios quedó refutada y se probó además la forma con 3^j, que no estaba escrita antes.
3. El orden de importancia (3) de la sección 3 (derivadas logarítmicas) no se usó: se calcularon todos los términos de grado 5 y 6 que el método permite.
4. Los valores Monte Carlo no se redondearon a racionales.
5. Tres ejecuciones cortas (segundos) coincidieron con otra en marcha: el control de intercambio en los cuatro contenidos mientras corría el contenido 2, y una comprobación de 10 s durante las maestras. Memoria siempre < 2,5 GB.
6. En `data/exact_higher_b565_six_two.json` la etiqueta «no picture change closes: zero» significa en realidad «los pesos de las piezas con iguales exponentes se cancelan exactamente».
7. Maestras de los cuárticos con dos T (`masters.py two`): censo hecho (32 y 33 maestras en E16B8B00F3E2 y B565D9970A05), ninguna es por sí sola de la forma 2^(n/6) 3^j y varias divergen sueltas; solo las sumas están en la rejilla. No da regla.

**Límites.**
* Un código y un autor en todo menos las cuentas de la tabla.
* Tensores con patas de carga oculta: mantienen la regla I (no sé proyectarlos sin el Clebsch de las patas). Faltan ahí términos verdaderos. El segundo código también se limita a patas singlete y cuenta 4524 términos nuevos; aquí entran 4226. La diferencia de 298 no la he resuelto (topes de grado de los tensores y ceros aplicados distintos; sin comprobar). **Las masas de la tabla completa son por tanto todavía incompletas en ese sector.**
* Estados de giro con oscilador, cuatro T a cinco o seis campos, seis T: sin método.
* 24 de las 63 maestras de seis campos no convergen en el reparto elegido: 12 monomios de W y 246 de tensores sin valor.
* Tres sorteos de W y seis de masas: indicaciones, no medidas. Sin búsqueda: «el mejor punto ya no es bueno» no dice que no haya otro mejor en la W completa.
* La constante c entre E y T usa la misma definición de conjugado en las dos fórmulas; no hay pares mixtos.

## 7. Títulos propuestos para el registro (solo propuestas)

* R7620 — Massless-vector exchange residue fixes the overall sign of four-twist quartics: c = +1 for untwisted and twisted fields in four A2^3 contents (numerical).
* R7621 — Content 2: all 20 non-zero four-twist quartics by direct integration agree with the algebraic route to 4e-6 (numerical).
* R7622 — Twist-free quartics are Lambda times sqrt 3 times a signed lattice sum with rational masters 1, ±1/2 (symbolic; 527 monomials checked).
* R7623 — All 1126 exact coefficients lie on sign · Lambda^(k−3) · 2^(n/6) · 3^j; the form with j = 0 is false; no simple lattice formula for n (numerical).
* R7624 — Five- and six-field twist-free coefficients as short sums of master integrals; the cheap zero rule gives no false zero on 392 five-field terms (numerical).
* R7625 — B565D9970A05 class 18 table rebuilt without rule I: counts equal to the second code; the degree-6 determinant invariant has coefficient Lambda^3 (numerical).
* R7626 — Degree-5 and degree-6 coefficients of class 18: 8 exact, 98 Monte Carlo, 12 fixed by hidden symmetry in W; 1076 mass terms (numerical).
* R7627 — The degree-10 vacuum of class 18 remains a zero of the complete W in three draws, V ≤ 5e-61, y_t = 0.79 (numerical).
* R7628 — The best certified point remains a zero of the complete W but keeps 3 of 12 thresholds; mu rises to 1e11 GeV and the top Higgs is lost in 2 of 3 draws (numerical).
* R7629 — Computed degree-5 and degree-6 coefficients do not reduce the draw dependence of the twelve quantities (numerical, three draws).

## 8. Siguiente paso exacto

1. Quitar la regla I también en los tensores con patas de carga oculta: proyectar cada tensor sobre los invariantes ocultos con las patas incluidas (`aw.invariant` sobre el monomio entero) y comparar la cuenta con los 4524 del segundo código.
2. Sobre esa tabla, repetir la cuenta de direcciones planas y el descenso conjunto de b565-descent **desde B**, que es el punto que aguanta, con μ y el peso del top dentro del coste.
3. Repetir con la regla corregida el techo de las 25 clases y la prueba entera de b565-top-rule.
4. Coeficientes: los que mandan están en grado 8 a 10. El camino no es Monte Carlo término a término sino la lista de maestras por grado (aquí 1, 3, 44 y 63 hasta seis campos) y la suma de signos de la red.

## 9. Cómo repetirlo

    source /tmp/exact-higher/env.sh   # P = python del venv, PYTHONPATH=src:agents/opus-5.5-high/scripts, ulimit -v 6000000, OPENBLAS_NUM_THREADS=1
    python exact_higher_exchange.py …; python exact_higher_direct.py …              # sección 1
    python exact_higher_structure.py grid|rational|formula|rule …; python exact_higher_masters.py four|five|two|six …   # sección 2
    python exact_higher_table.py raw ../data/b565_classes.json 18 RAW.pkl FLAGGED.pkl          # 22 min
    python exact_higher_table.py finish RAW.pkl FLAGGED.pkl FIELDS.pkl ../data/b565_descent_zeros.json TABLE.pkl REPORT.json   # 5 min
    python exact_higher_b565.py list|five|six …; python exact_higher_apply.py table TABLE.pkl FIELDS.pkl OUT.pkl OUT.json five.json six.json six2.json masters6.json six_new.json
    python exact_higher_apply.py carry OLD.pkl OUT.pkl POINTS.jsonl TAG NEW.jsonl 2000|2001|2002; python exact_higher_compare.py NEW.jsonl OUT.json

El orden de los archivos de valores importa (el último manda). Las tablas `.pkl` no se guardan (se regeneran); cada argumento está en la cabecera de su script. No se ha ejecutado pytest ni Lean.

# Criterios, escritos y subidos antes de calcular

**Leído antes.** Informes `twist-phase.md`, `higher-couplings.md`, `b565-descent.md` (@ 759bc831) y el código `higher_couplings_{algebra,amplitude,exchange,five}.py`, `twist_phase.py`, `twist_phase_run.py`. No se ha calculado nada.
Un solo código y un solo autor en todo lo que sigue, salvo donde se diga.

## 1. El signo (control (d) de twist-phase)

**Montaje.** Amplitud ψ_i ψ̄_i φ_j φ̄_j con i, j campos de giro, cosida con `twist_phase.Four.blocks` (misma fórmula, misma κ, sin tocar nada). Estados conjugados definidos igual para campos E y T:
el bosón conjugado es el ket |K0 − a> con la fase que hace su función de dos puntos con |a> igual a +1 (para T, la fase −κ(K0 − a); para E, el cociclo);
el fermión conjugado es la supercarga de la otra quiralidad actuando por la izquierda sobre ese ket; el bosón conjugado en imagen 0 es solo su parte k·ψ (operador de la red por la izquierda).
El residuo del polo sin masa se lee del coeficiente principal del canal en que φ̄_j y φ_j (o ψ_i y ψ̄_i) se juntan: no hace falta integrar.
**Prueba.** R = c · Q_i·Q_j con Q las cargas pares bajo N. La constante c (signo y módulo) se mide en pares E con el programa ya existente y las mismas definiciones de conjugado (sin el signo libre `sg` que `higher_couplings_exchange.py` absorbe).
* *Pasa* si (i) c es la misma en todos los pares E probados (≥ 20, con Q_i·Q_j de los dos signos); (ii) en todos los pares T probados (≥ 20, incluidos i = j y Q_i·Q_j de los dos signos) R/(Q_i·Q_j) = c con error < 1e-6;
  (iii) el resultado no cambia al poner en el canal cosido el par de fermiones en vez del de bosones.
* *Sensibilidad:* cambiar ρ en 1/2 debe cambiar el signo en los pares T (si no lo cambia, la prueba no ve lo que tiene que ver y se dice).
* **Veredicto «fijado»:** (i)-(iii) pasan en E16B8B00F3E2 (o en el contenido en que haya cuárticos de cuatro T no nulos y se pueda montar). **«Queda libre»:** se dice exactamente qué signo y por qué. Si los estados conjugados no caen en el módulo que maneja el código, se dice y no se fuerza.
* Se cuenta toda regla o convención probada. No se ajusta ningún signo mirando el resultado en los pares T: las convenciones se fijan en los pares E.
**Contenido 2 directo.** Los 18 monomios no nulos que faltan, al menos un reparto cada uno, contra la ruta algebraica (tolerancia 1e-5 relativa). Tope 45 minutos de máquina; se dice cuántos entraron.

## 2. Estructura

Conjetura a probar (C): todo coeficiente de árbol de grado k en el punto racional es (signo) · Λ^(k−3) · 2^(n/6) · r con r racional de numerador y denominador pequeños (r = 1 a grado 4), o una suma corta de tales.
* **Datos:** todos los valores exactos que hay: cuárticos de los contenidos 28, 2, E16B8B00F3E2 y B565D9970A05, quintos sin T del 28 (392) y los que se calculen aquí. Para cada uno: n = 6·log2(|valor|/Λ^(k−3)); «cumple» si dista de un entero menos de 1e-4 (cuárticos) o 1e-5 (quintos exactos), con r en {1, 3/4, 1/2, 3/2, …} declarado. Los Monte Carlo no prueban nada sobre (C) y no se usan.
* **Lo que se intenta demostrar** (y se etiqueta `symbolic` solo si queda escrito paso a paso): (a) cuárticos sin T: cada pieza es un cociente de funciones Gamma de tercios y sextos; con la fórmula de duplicación eso es Λ por 2^(m/3) por un racional; (b) con dos T: lo mismo en la cubierta, con ₂F₁(−1); (c) con cuatro T: la suma de red.
  Para cada caso: fórmula de n a partir de datos de la red (normas de las partes impares, número de campos movidos por N, exponentes), **ajustada sobre la mitad de los datos y probada sobre la otra mitad** (reparto por paridad del índice del monomio en la lista ordenada). *Pasa* si acierta todos los no nulos de la mitad de prueba; si falla alguno, se da la tasa y no se llama regla.
* **Factorización:** si un coeficiente de grado 5 o 6 queda determinado por polos (sin masa y masivos) de productos de cúbicos y cuárticos. Para amplitudes de campos todos quirales no hay polo sin masa a momento cero; se dice si esto deja o no un término de contacto libre. Sin demostración, es `heuristic`.
* **Regla de ceros con campos E:** se comprueba contra los quintos exactos sin T del 28 (176 ceros) y del B565: ceros que ve, falsos, no vistos. Es su primer control con integración.
* (C) se da por **refutada** si un solo valor exacto (error < 1e-6) no cumple con ningún r de la lista; por **sostenida a grado k** si todos cumplen, siempre como ajuste numérico salvo lo demostrado.

## 3. Coeficientes de B565D9970A05 clase 18

Tabla `z18.pkl` de b565-descent (74 campos; W hasta grado 10). Orden de importancia: (1) los 10 términos de grado 5 de W; (2) los 146 de grado 6 de W que la regla no anula; (3) términos de masa y Yukawa de grado total 5 y 6 por el peso con que entran en las cantidades de los doce puntos en el mejor punto (derivada logarítmica de cada cantidad respecto del coeficiente, calculada antes de sustituir nada), hasta donde llegue el tiempo.
* Sin T, grado 5: forma cerrada (`higher_couplings_five.Five`), dos ordenaciones, acuerdo < 1e-6 → «exacto». Con dos T o grado 6: Monte Carlo (`higher_couplings_mc.best`), dos semillas y, si existen, dos repartos de imagen; «exacto hasta error e» con e la mayor de la dispersión y el error estadístico; se pone en la tabla solo si e < 10 % o si |valor| + 3e < 0,05 (cero). Lo demás sigue al azar y se cuenta.
* Controles: identidad gauge de los quintos con los generadores del contenido (violación < 1e-6 para los exactos; para los Monte Carlo, compatible con su error), independencia de imagen/ordenación; cruce donde haya suma de red. Lo que no se haga se dice.
* Se da la cuenta de los 23 321 monomios: exactos, exactos hasta error, cero (por regla / por integración), estructuralmente determinados (solo si la sección 2 da una regla que pasa su prueba), al azar.

## 4. Reevaluación (sin búsqueda nueva)

Con `b565_descent.py` (seguimiento `carry`/`cross`, certificado en 113 bits con `sharp` + `fine`): el mejor punto certificado (columna 1) y el vacío de grado 10 (B) se llevan de la tabla del sorteo 2000 a la tabla con los coeficientes nuevos, en los sorteos 2000, 2001 y 2002 de lo que queda al azar. Cuenta como vacío solo con V < 1e-50, residuos relativos < 1e-9, 24 de 24 generadores ocultos. Si el punto se mueve se sigue; si no se llega a un cero se dice.
* Los doce puntos con los umbrales de b565-descent §2, sin cambios, seis sorteos de masas.
* **Dependencia del sorteo:** para cada cantidad, el rango (máx − mín) en décadas entre los tres sorteos de W, antes y después de poner los coeficientes nuevos. «Mejora» si el rango baja a menos de la mitad; «no cambia» si no. Con tres sorteos es una indicación, no una medida.
* Cuenta «números elegidos contra cantidades reproducidas» en cada punto.

## 5. Qué no se hará

Ninguna búsqueda nueva de vacíos, ningún descenso. Nada de género 2 (seis T). Si el tiempo (cuatro horas) no llega a la sección 4, se dice hasta dónde se llegó. Un proceso, `nice -n 10`, < 2,5 GB, sin subagentes, sin pytest ni Lean.
