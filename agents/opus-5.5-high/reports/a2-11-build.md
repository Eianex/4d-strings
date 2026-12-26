# La permutación 2·3·6 sobre A₂¹¹ construida como modelo de cuerdas

Tarea `a2-11-build`, `opus-5.5-high` (Fable 5.2), 26 de diciembre de 2026. IDs propuestos R7920 a R7929 (solo propuestas). Sin PR.
**Este archivo contiene por ahora solo los criterios, subidos antes de calcular nada.** El resultado se escribirá encima.

## Criterios (fijados antes de calcular)

Leído antes de escribir esto: `RULES.md`, `MANDATE.md`, la conversación original, el informe `d4-left-order6.md` y su programa, las
secciones 207 a 214 de la nota, los últimos comentarios de #605, #606 y #857, los registros R126, R130, R173, R185, R220, R254,
R263, R361, R398, R1120, R1127, R2242, R5008, y el código `strings4d.front_a3` (motor exacto de R1120) y `strings4d.front_a29`
(obstrucción y caracteres del levantamiento, R2242). Nada calculado todavía. A mano solo he contado: los ángulos izquierdos de g
(1/2; 1/3, 1/3; 1/6, 1/6, 1/3, 1/3, 1/2 en ocho planos complejos) y que el giro de 60° o de 180° de un plano A₂ derecho actúa
como −1 sobre su grupo de pegado Z₃ y el de 120° como +1. Lo digo para que conste qué espero: que la condición que decide sea si
la permutación actúa sobre el grupo de pegado de L como lo hace el giro derecho, y que sin desplazamiento el grupo sea
SU(3)₂ × SU(3)₃ × SU(3)₆.

**Objeto.** L = A₂¹¹ más un código ternario C de dimensión 4, autoortogonal, sin palabras de peso 3, invariante bajo la
permutación de bloques σ = (1 2)(3 4 5)(6 7 8 9 10 11), con C⊥/C = Z₃³ y la forma de A₂³. Se toman **todos** los códigos que
devuelva la búsqueda de `d4_left_order6.invariant_codes` para ese tipo (se dirá si es exhaustiva) y se clasifican por la clase
de conjugación de la acción de σ sobre C⊥/C dentro del grupo ortogonal de la forma (48 elementos: permutaciones con signos).

**Pegado.** Γ = {(x, y) en L* ⊕ (A₂³)*: φ[x] = [y]} con φ una isometría de C⊥/C en el grupo de pegado de A₂³ (norma por norma
módulo 2), de modo que Γ es par y autodual de signatura (22, 6). Hay 48 pegados por código. Se toman los invariantes: los φ con
φ σ = ρ φ, donde ρ es la acción del giro derecho. Dos pegados que difieren en un automorfismo de A₂³ que conmuta con el giro
derecho dan el mismo modelo.

**Giro derecho.** Rotaciones de los tres planos A₂ con supersimetría de la hoja de universo intacta (el giro actúa igual sobre
bosones y fermiones derechos): Z6-II = (1/6, 1/3, 1/2) y Z6-I = (1/6, 1/6, −1/3), en cualquier orden de planos. Las dos actúan
sobre el grupo de pegado como (−, −, +) en algún orden. La supersimetría del espacio-tiempo no se exige: se dirá cuántas
quedan (gravitinos sin masa).

**Qué cuenta como consistente. Solo esto puede excluir el modelo:**
1. g conserva Γ (matriz entera) y la forma.
2. Levantamiento: f(p) = p·g³p mod 2 sobre Γ. Si es cero, levantamiento estándar de orden 6. Si no, el orden se dobla; se toma
   entonces el desplazamiento λ/12 que lo devuelve a orden 6 (R2242) y se dice. El desplazamiento es parte del modelo, no un
   arreglo, pero cambia el grupo: se dirá cuál queda.
3. Invariancia modular: cierre de los 36 pares Z(gᵃ, gᵇ) bajo T y S en el motor exacto (defecto < 10⁻⁸). La igualdad de niveles
   en cada sector girado es parte de este cierre (T⁶ sobre el sector de g); además se dará a mano la energía del vacío por sector.
4. Multiplicidades enteras y no negativas en todos los estados sin masa de los seis sectores.
5. Taquiones: se cuentan los estados con niveles iguales por debajo de masa cero, sector por sector. Un taquión **no** excluye:
   se informa (sector, nivel, cargas).

**Si falla.** Variante consistente más cercana, por este orden y diciendo exactamente qué se cambió: (a) otro pegado u otro
código; (b) otro orden de los planos derechos; (c) desplazamiento en la red fija (múltiplos de 1/6 de I*, y los de 1/12 si el
orden se dobla); (d) otro giro derecho de orden divisor de 6 con supersimetría de hoja de universo (incluidos los que no dejan
supersimetría en el espacio-tiempo, y el giro con (−1)^F); (e) permutar además planos derechos (ya fuera de la clase: se diría).
No se cambia nunca la permutación izquierda: si con ella no hay modelo, el resultado es «no hay modelo consistente con la
permutación literal bajo estas hipótesis», con las hipótesis.

**Espectro sin masa** (solo si pasa 1 a 4). Grupo gauge con niveles (raíces = vectores sin masa con carga; nivel = 2/norma);
materia quiral por sector con multiplicidades, descompuesta en representaciones por sus pesos; anomalías: tensor cúbico de las
cargas de Cartan (cero equivale a que no hay anomalía cúbica no abeliana ni abeliana), traza lineal (gravitatoria mixta) y, si
hay U(1), las mixtas con cada factor; se admite una sola U(1) anómala con las proporciones de Green-Schwarz.

**Lectura contra el experimento, fijada:** (i) ¿hay un SU(3) con tripletes quirales (color)? (ii) ¿un SU(2) (factor propio o
dentro de otro SU(3)) con dobletes? (iii) ¿una U(1) con las cargas medidas de Q, u, d, L, e? (iv) ¿el espectro es quiral?
(v) número neto de familias, el que sea. Cada respuesta con una de tres palabras: derivado, elegido, desconocido. Un número de
familias distinto de 3, estados extra o niveles distintos entre color y débil son preguntas abiertas, no defectos.

**Control.** A₂¹² en D = 2 solo si sale barato con el mismo programa (red fija, pegado, levantamiento, cierre); si no, se dice
que no se hizo.

**Límites aceptados de antemano.** Punto racional de los módulos (la red derecha es A₂³ exacta). Coeficientes en float64 con
características exactas (motor de R1120). Un código, un autor, nadie lo revisa. Solo los primos 2 y 3.

## Enmienda a los criterios (26 de diciembre, después de ver los tres espectros sin desplazar)

Ya visto al escribir esto: los tres modelos sin desplazar (Z3, Z6-I, Z6-II, este con intercambio de dos planos derechos) pasan 1 a
4, no tienen taquión y son **vectoriales**; ninguna de las otras 11 clases de desplazamiento de orden 6 cumple la igualdad de
niveles. La vectorialidad tiene una razón: −1 sobre Γ conmuta con g, invierte las cargas y conserva la helicidad.
Los criterios solo preveían desplazamientos «si falla». No falla, pero la pregunta (iv) se queda en «no» por esa simetría, así
que se añade una prueba **no prevista**: desplazamientos h = v/N con v en I y N = 12 o 18 (g de orden N), clases módulo I*,
con N h²/2 entero. Se cuentan todas; se calcula el espectro solo de una muestra, elegida por el álgebra que queda en el sector
sin girar (primero las que dejan un SU(3) y además un SU(2) o SU(3)), y se dirá cuántas de cuántas. Las mismas condiciones 1 a 5.
No se busca un número de familias ni se optimiza nada. Tope: dos horas de cálculo.
