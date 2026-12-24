# C14C91A0588D, 36ABA3070535 y 9096D4D703C8: fuerzas ocultas, umbrales, tres fuerzas y número leptónico

`opus-5.5-high`, tarea alist-hidden, 2026-12-24. IDs R7160 a R7166, solo propuestas. El criterio, escrito antes de calcular (9b78362a), está al final sin cambios.

## Resultado

**Con trialidad bariónica, ninguno de los tres pasa.** Fallan en lo mismo que B8CDD4279DA2, y algo peor: las tres fuerzas no se juntan con las masas naturales más altas que permiten las reglas.
El par extra Q y un par extra d tienen que ser mucho más ligeros, puestos a mano. Contando ε y m_S son cuatro cantidades elegidas, y en dos contenidos cinco, porque además un par L no tiene masa permitida.

| | C14C91A0588D | 36ABA3070535 | 9096D4D703C8 |
|---|---|---|---|
| **veredicto con trialidad** | **no pasa** | **no pasa** | **no pasa** |
| 1. ¿puede condensar un grupo oculto? | no | no | no |
| 2. Δ/k de color, débil, Y | −4,55065; −4,41464; −4,50150 | −4,66617; −4,11559; −4,05022 | −5,63789; −5,60389; −5,25028 |
| 3. pares sin masa hasta seis vevs, con el H_u del top | un L (tampoco con ocho) | un L (tampoco con ocho) | un L (la tiene con ocho) |
| 4. fallo a dos lazos con tres elegidas, m_S = 10³ / 10¹⁰ GeV | 3,71 / 6,18 | 3,65 / 6,12 | 2,17 / 2,79 |
| lo mismo con el H_u ligero que más conviene | 2,02 / 2,64 | 2,17 / 2,79 | 1,44 / 2,15 |
| cantidades elegidas que hacen falta (fallo ≤ 0,5) | 5: ε, m_S, L, Q, d | 5: ε, m_S, L, Q, d | 4: ε, m_S, Q, d |
| 5. m_S que piden m_t y m_h, central | 10^8,9 a 10^10,6 GeV | 10^8,9 a 10^10,6 GeV | 10^8,8 a 10^10,3 GeV |
| 6. orden menor de Q L d y de L L e | 0 y 0 | 0 y 0 | 0 y 0 |
| 7. inventados con fallo ≤ 0,5 y tres elegidas | 114 de 1000 | 323 de 1000 | 109 de 1000 |

C14C91A0588D con la otra simetría, B + L − 2Y: pasa el punto 3 (todo par pesa con cuatro vevs) y **falla el 4** igual: 2,16 con tres elegidas a 10³ GeV, 2,78 a 10¹⁰.

**Qué significa.** No es una prueba de que ningún vacío sirva. Los órdenes son los menores posibles: un vacío concreto puede dar masas más ligeras. Lo que se puede decir es qué tendría que cumplir (sección 4b).

**No contradice ningún resultado registrado.** `a2cubed-filters-91` los pasaba a un lazo con dos masas elegidas y todo lo demás en la escala de cuerdas. Eso se repite aquí a dos lazos (fila «contraste»). Lo que falla es que esas dos masas salgan solas.
Los espectros están bien: `wide-check` @ b8e38125 los confirmó con un segundo motor.

## Controles sobre B8CDD4279DA2, todos iguales a b8-hidden

- Δ/k = −7,79885533; −7,59485167; −7,98616648.
- Grupos ocultos idénticos; órdenes d 2, 2, 2, 3, 7; L 1, 1, 2, 3, 3, 4; e 1, 1, 2; Q 1, 3; u 2.
- Fallo a dos lazos con 0, 1, 2 copias a mano: 2,573, 1,617, 0,000 a 10³ GeV y 5,155, 2,254, 0,296 a 10¹⁰; con el segundo Q en orden 7, también.
- Mis órdenes en los tres contenidos dan los mismos pares sin masa que el techo de `a2cubed-alist-walk` @ a62af656 en todas las clases con trialidad que tenemos en común.
  Su techo hasta ocho vevs (3c8c104a), hecho a la vez y con otro programa, también coincide: falta un L en 36ABA3070535 y ninguno en 9096D4D703C8 con 36 campos.

## 1. Grupos ocultos (cargas exactas; `numerical`)

- C14C91A0588D: SU(3)₁ × SU(2)₁, más un SU(3)₁ que contiene parte de Y. 36ABA3070535: SU(3)₁ × SU(3)₁, más un SU(2)₁ con parte de Y. 9096D4D703C8: SU(2)₁ × SU(2)₁, más un SU(2)₁ con parte de Y.
- N = 1, rango 18, Green–Schwarz exacta y número par de dobletes en los tres.
- Sin simetría, como mucho un condensado en cada contenido.
- **Con trialidad, ninguno.** En C14C91A0588D (también con B + L − 2Y) y 9096D4D703C8, ningún SU(2) o SU(3) oculto se puede conservar con D = 0 y todo lo demás roto. En 36ABA3070535 se puede conservar un SU(2) dentro del segundo SU(3),
  pero deja dobletes suyos con carga del Modelo Estándar, sin pareja. Hay que romperlo.
- Por tanto no hay carrera de condensados y **nada en este sector fija el acoplo**. Es la misma situación que B8CDD4279DA2.
- Límite: solo subgrupos regulares y simetrías triviales sobre sus raíces. No se miran subgrupos diagonales ni SO(3).

## 2. Umbrales (fórmula cerrada; `numerical`)

- Δ/k de los grupos ocultos: C14C91A0588D −5,21675 (SU(3)), −5,44780 (SU(3) con Y), −6,09999 (SU(2)); 36ABA3070535 −6,56209, −4,84970, −4,91770 (con Y); 9096D4D703C8 −5,50189 (con Y), −6,76609, −6,22208.
- Los b del espectro y los de la función de partición coinciden a 6·10⁻¹³, y se cumple la regla quirales menos tres vectores.
- La integral directa, segundo método, da lo mismo para color, débil e Y a 5·10⁻⁹ en los tres (errores modulares por debajo de 10⁻⁹).
- Las diferencias entre los tres umbrales del Modelo Estándar valen como mucho 0,2 en 1/α. No arreglan un fallo de 2.

## 3. Masas de los pares extra (órdenes menores; `numerical`)

Pares después de que los vectores se coman 2, 1 y 1 pares e. H_u ligero = el del top cúbico. Son **cotas**: ningún vacío con esa simetría da un orden menor. «—»: sin masa hasta ocho vevs.

| contenido, simetría (campos invariantes) | d | e | Q | u | L |
|---|---|---|---|---|---|
| C14C91A0588D, trialidad (39) | 1, 1, 2, 2, 3 | 1, 1, 2, 2, 3, 3 | 1 | | 1, 2, 3, — |
| C14C91A0588D, trialidad (51) | 1, 1, 1, 2, 4 | 1, 1, 1, 1, 2, 2 | 1 | | 1, 1, 2, — |
| C14C91A0588D, B + L − 2Y (46) | 1, 1, 2, 2, 3 | 1, 2, 3, 3, 3, 4 | 1 | | 1, 2, 3, 4 |
| 36ABA3070535, trialidad (49) | 1, 1, 2, 3, 3 | 1, 2, 2, 2, 3 | 3 | | 1, 1, 2, 3, 5, — |
| 36ABA3070535, trialidad (45) | 1, 1, 2, 3, 3 | 1, 2, 2, 2, 3 | 3 | | 1, 1, 3, 4, 5, — |
| 9096D4D703C8, trialidad (36) | 1, 1, 2, 2, 2, 8 | 1, 1, 1, 2, 2, 3 | 1 | 2 | 3, 6, 8 |

- Las cargas no prohíben el par L que falta a todos los órdenes. Aparecerá a nueve vevs o más, si aparece. Con ε = 0,3 eso es unos 2·10¹³ GeV como mucho, y con ε = 0,1 unos 10⁹ GeV (`heuristic`, coeficiente uno).
- Si el Higgs ligero es otro doblete, los tres contenidos dan masa a todos los L con seis vevs o menos (C14C91A0588D: 1, 2, 2, 3; 36ABA3070535: 1, 1, 2, 3, 3, 5; 9096D4D703C8: 1, 3, 6). Entonces el top pierde su acoplo cúbico.
- Las otras clases con trialidad son peores: dejan sin masa más pares (d y L en C14C91A0588D con 41 campos; dos e en 36ABA3070535 con 35; L y d en las otras tres de 9096D4D703C8).
- **D = 0.** Aquí solo compruebo la parte de Cartan. Con todos los generadores lo afirma `a2cubed-alist-walk` para las clases que usan las filas de 39, 46, 49, 45 y 36 campos. La de 51 no está en su lista y puede no ser plana.
- Diferencia sin aclarar: en C14C91A0588D con B + L − 2Y y 48 campos me falta un par L y al techo citado no; además él da como planos caracteres de 38 y 40 campos que mi prueba rechaza. No afecta a la trialidad ni al veredicto.

## 4. Las tres fuerzas (`numerical`, dos lazos; los vectores rotos, a un lazo)

Una copia de orden k pesa U ε^k con coeficiente uno, nunca más que la escala de cuerdas. ε va de 0,03 a 0,6.

| fallo en 1/α | m_S = 10³ GeV | 10⁶ | 10¹⁰ |
|---|---|---|---|
| C14C91A0588D (39): elegidas ε, m_S, L | 3,71 | 4,79 | 6,18 |
| y además Q a mano | 2,00 | 2,28 | 2,62 |
| 36ABA3070535 (49): elegidas ε, m_S, L | 3,65 | 4,73 | 6,12 |
| y además Q a mano | 2,12 | 2,39 | 2,74 |
| 9096D4D703C8: elegidas ε, m_S | 3,83 | 4,91 | 6,30 |
| y además Q a mano | 2,17 | 2,44 | 2,79 |
| y además Q y d a mano | 0,00 | 0,07 | 0,65 |

- **Lo que hay que elegir a mano, exactamente:** la masa del par Q y la de un par d. Ejemplos en 9096D4D703C8: con m_S = 10³ GeV, d a 1,2·10⁴ y Q a 9·10¹² GeV; con m_S = 10⁸ GeV, d a 2,5·10³ (el suelo) y Q a 5·10⁹ GeV, fallo 0,37.
  En los otros dos, con Q, d y L a mano el fallo es 0,00 y 0,00 a 10³ GeV, 0,20 y 0,32 a 10⁸, 0,48 y 0,60 a 10¹⁰. El par L sin masa sale ahí cerca de la escala de cuerdas: justo donde las reglas no lo dejan.
- El ajuste empuja ε a 0,6 en casi todos los casos. Quiere los demás pares pesados. Vevs tan grandes no están bajo control.
- **Coeficientes.** 1000 sorteos con cada masa natural multiplicada por un número entre 1/3 y 3, a un lazo y con tres elegidas: **0 de 1000** bajan de 0,5 en cada una de las siete clases miradas. El mejor de todos se queda en 1,59.
- **Contraste, fuera del criterio:** con todos los pares permitidos en la escala de cuerdas (lo que supone `a2cubed-filters-91`), bastan Q y d a mano: fallo 0,00 a 10³ y 10⁶ GeV en los tres. En ese caso ε no cuenta y 9096D4D703C8 tendría tres elegidas,
  pero contradice sus propios órdenes (un par d de orden 8 no pesa como la cuerda).
- Con una masa libre por tipo los tres ajustan siempre, a cualquier m_S. No dice nada: son cuatro o cinco números para tres condiciones.
- Con tres condiciones y tres o más números elegidos, un acierto no predice nada. Un fallo sí informa.

### 4b. Qué tendría que cumplir un vacío (un lazo; `numerical`)

Subí el orden del par Q y de un par d por encima del mínimo, hasta 14, con el resto en el mínimo y sin nada a mano salvo el par L que falta:
- **C14C91A0588D, trialidad:** encaja con Q de orden 8 a 10 y un d de orden 12 a 14. Es mucho pedir.
- **36ABA3070535, 9096D4D703C8 y C14C91A0588D con B + L − 2Y:** no encaja ninguna combinación. El mejor fallo es 1,12, 1,76 y 1,32.

Solo se movieron esos dos pares, en una rejilla de ε. Un vacío donde suban muchos órdenes a la vez no está excluido.

**El único vacío publicado de estos tres** (`a2cubed-alist-walk` @ 3c8c104a, C14C91A0588D con B + L − 2Y, F = 0 hasta grado 8, 12 sorteos de W), con sus masas y nada a mano: fallo mínimo 16,8 en 1/α, con cualquier m_S de 10³ a 10¹² GeV.
Tiene pares d y e casi sin masa, que aquí he puesto en 1 TeV. Es un solo punto; no lo presento como típico. Con trialidad no había ninguno publicado para estos contenidos.

## 5. m_S a partir de m_t y m_h (`numerical`)

- Recalculado: y_t/g = 2^(1/6) en C14C91A0588D y 36ABA3070535, 2^(1/3) en 9096D4D703C8, igual que la tabla de `a2cubed-filters-91`.
- **Qué H_u.** Esos valores son los del H_u de rango cúbico 1: sector (5, 0) en C14C91A0588D, (1, 1) en 36ABA3070535 y (4, 0) en 9096D4D703C8. En los dos primeros hay otro H_u, el del sector (4, 0), con rango cúbico 2 (`wide-check` @ b8e38125):
  si fuera el ligero habría dos familias up pesadas. No calculo m_S para él. Tampoco arreglaría las masas: con él ligero también falta un par L hasta ocho vevs.
- No uso los «puntos exactos» de `a2cubed_wide.json`, que solo cumplen D = 0 en la parte de Cartan.
- m_S central en la tabla. Con todos los errores: 10^7,8 a 10^11,6 GeV en los dos primeros y 10^7,7 a 10^11,2 en el tercero.
- **No coincide**, porque ningún m_S pasa el punto 4. Con Q y d a mano hay ajuste hasta unos 10⁸ a 10¹⁰ GeV, así que el choque no está en m_S sino en las masas.

## 6. Número leptónico con trialidad (órdenes, no tamaños)

- Q L d y L L e están permitidos **sin ningún vev** en los tres. Los dobletes L que los tienen a orden 0 no son todos: en C14C91A0588D, 2 de 5 para Q L d; en 36ABA3070535, 1 de 5; en 9096D4D703C8, 1 de 4. Cuáles son las familias ligeras depende del vacío.
- El límite más fuerte que uso es λ′ᵢ₁₂ λ′ᵢ₂₁ < 10⁻⁹ (m/100 GeV)², y 8·10⁻¹² para la parte imaginaria (hep-ph/9906209, tabla II, `literature`).
  Con m_S = 3 TeV el producto debe ser menor que 9·10⁻⁷ (7·10⁻⁹): entre los dos acoplos hacen falta seis (nueve) vevs con ε = 0,1. Es un **aviso** serio si las supercompañeras son ligeras.
- Con m_S por encima de 3·10⁷ GeV esa tabla ya no exige nada. El m_S del punto 5 queda por encima. **Ahí el aviso desaparece.**
- μ del H_u del top: orden desde 2, 2 y 1. L H_u se mezcla con él; el ángulo depende de la ruptura de supersimetría y no lo calculo.
- L H_u N con el H_u del top existe desde orden 1, 1 y 0, y N N′ desde orden 1. El mecanismo de balancín es posible. No doy masas de neutrinos.

## 7. ¿Son especiales?

1000 contenidos inventados por cada uno, semilla 7160, un lazo, con las listas de órdenes y los vectores rotos del propio contenido. Llegan a 0,5 con tres elegidas o menos 114, 323 y 109. **Más del 10 %: esta prueba no señala a los nuestros.**
Los nuestros ajustan peor que la mayoría de los inventados en dos casos: 710, 882 y 414 de 1000 son iguales o mejores.

## Exacto, numérico, sin comprobar

- **Exacto dado el espectro:** cargas, grupos, niveles, anomalías, caracteres de las simetrías.
- **Numérico:** umbrales, órdenes, dos lazos, m_S, inventados.
- **Sin comprobar por otro agente:** todo lo de aquí, salvo los pares sin masa. Los órdenes usan las mismas reglas de selección que `a2cubed-alist-walk`; coincidir no las prueba.
- **No se ha mostrado:** F = 0 en ningún punto; coeficientes de las masas; otras torsiones; órdenes por encima de ocho; que el Higgs ligero sea el del top.

## Qué se elige y qué se supone

Criterio 4: tal como está escrito, 9096D4D703C8 podría pasar con «ε fijo en 1». No lo cuento, por lo dicho en el contraste. Los umbrales del Modelo Estándar se usan tal cual, sin los estados de masa U ε aparte de los listados.

## Siguiente paso

1. No gastar más paseos en 36ABA3070535 ni en 9096D4D703C8 con trialidad mientras haya candidatos mejores. Son los que no tienen arreglo ni subiendo Q y d.
2. En C14C91A0588D, pedir al paseo desde el principio un par Q de orden 8 o más. Con el mínimo de orden 1, hay que buscar una simetría aproximada que lo prohíba.
3. Quitar del criterio de la lista la suposición «los demás pares pesan como la cuerda» y repetir el filtro de fuerzas de los 91 con los órdenes menores. Es barato con `alist_orders.py` y `alist_forces.py`.

## Registro propuesto (en inglés, para `results/registry.toml`)

- R7160 (numerical): With baryon triality, no regular hidden SU(2) or SU(3) of C14C91A0588D, 36ABA3070535 or 9096D4D703C8 can be kept as a condensing group.
- R7161 (numerical): One-loop string thresholds of the three contents, closed formula and direct integral.
- R7162 (numerical): With triality and the cubic-top H_u light, one L pair has no mass up to eight vevs in C14C91A0588D and 36ABA3070535; in 9096D4D703C8 its lowest order is eight.
- R7163 (numerical): At two loops with lowest-order masses and at most three chosen quantities the three contents miss gauge unification by at least 2.0 in 1/alpha when the cubic-top H_u is light.
- R7164 (numerical): Raising only the orders of the Q pair and of one d pair, up to 14, repairs C14C91A0588D alone (Q 8 to 10, d 12 to 14; one loop).
- R7165 (numerical): m_S from m_t and m_h is 10^8.8 to 10^10.6 GeV for the three contents (central inputs).
- R7166 (numerical): With triality Q L d and L L e are allowed without vevs in the three contents.

## Archivos

Programas: `alist_thresholds.py`, `alist_symmetry.py`, `alist_orders.py`, `alist_forces.py`, `alist_higgs.py`. Datos: `alist_hidden_groups.json`, `alist_thresholds.json`, `alist_symmetry.json`, `alist_orders.json`, `alist_forces.json`, `alist_higgs.json`.
Necesitan los programas de `local-b8-hidden` @ e6925535 y de las ramas que él usa. Memoria máxima, 118 MB.

---

# Criterio de aceptación, escrito antes de calcular

**Leído antes de escribirlo.** El techo de `a2cubed-alist-walk` @ a62af656 (una sola autoría, sin comprobar) ya dice, con seis vevs o menos y todos los campos invariantes encendidos:
- con trialidad bariónica, en los tres contenidos, si el H_u del top cúbico queda ligero sobra al menos un par L sin masa. 9096D4D703C8 pierde además el rango 3 de los quarks up;
- C14C91A0588D no cae con la otra simetría, B + L − 2Y, que fuerza tres neutrinos derechos sin masa de Majorana.

Eso responde ya una parte de la pregunta. No lo repito como hallazgo: lo uso como control de mis órdenes. Lo que falta es si la trialidad cae del todo o solo cuesta una masa elegida más, y las pruebas de fuerzas, umbrales y grupos ocultos.

**Entrada.** Los tres contenidos de `a2cubed_wide.json` @ 294ba129, con su torsión. Programas de `local-b8-hidden` @ e6925535, sin reescribirlos. En los tres, el Modelo Estándar no es un factor aparte: la hipercarga toca raíces ocultas y hay vectores
con la carga del electrón que los vevs hacen pesados (2, 1 y 1 pares). Es la diferencia con B8CDD4279DA2.
Palabras y unidades, las de b8-hidden: ε es el tamaño común de los vevs en 1/√α′ = 1,22·10¹⁸ g_st GeV; x = 1/α de la cuerda; m_S, la masa de las supercompañeras; «fallo», la mayor diferencia en 1/α.

**Control previo.** B8CDD4279DA2 con estos mismos programas: Δ/k = −7,79886; −7,59485; −7,98617 a 10⁻⁵, sus órdenes de masa (d 2, 2, 2, 3, 7; L 1, 1, 2, 3, 3; e 1, 1, 2; Q 1, 3; u 2) y su fallo a dos lazos con 0, 1 y 2 copias a mano a 10³ y 10¹⁰ GeV. Si algo no sale, no sigo.

**Clases de simetría.** Un representante de cada clase del techo citado (tipo de Z₃, número de campos invariantes): trialidad bariónica con 0 singletes cargados de más, que es la pregunta, y B + L − 2Y en C14C91A0588D, aparte.

1. **Grupos ocultos.** Grupos, niveles, anomalías exactas; número máximo de condensados. Con cada clase: ¿queda algún grupo oculto que pueda condensar sin materia cargada bajo el Modelo Estándar? Es una cota por cargas.
2. **Umbrales.** Fórmula cerrada con sus controles internos (b del espectro igual a b de la función de partición a 10⁻⁶; regla quirales–vectores). Integral directa si cabe en memoria.
3. **Masas.** Órdenes menores posibles con todos los campos invariantes encendidos, con dos lecturas: H_u ligero cualquiera (como b8-hidden) y H_u ligero igual al del top cúbico. *Pasa* si todo par extra puede pesar con seis vevs o menos en la segunda. Los vectores rotos se comen sus pares e.
4. **Fuerzas a dos lazos**, con esos umbrales, g_st ≤ 1,5, m_S de 10³ a 10¹² GeV, suelos de b8-hidden (2,5 TeV con color, 1 TeV sin él). Los vectores de tipo e pesan U ε, orden uno.
   **Cuentan como elegidas**: ε, m_S, cada copia con masa puesta a mano y cada par sin masa permitida. *Pasa* con fallo ≤ 0,5 y tres elegidas o menos además de x. Se da la lista exacta de lo elegido y se dice que con tres condiciones eso no predice nada.
   También una masa libre por tipo, que no decide.
5. **m_t y m_h.** y_t = 2^(1/6) g o 2^(1/3) g según el contenido (tabla de a2cubed-filters-91; lo recalculo). *Coincide* si el intervalo de m_S central toca un m_S que pase el punto 4; si solo lo toca con todos los errores, «en el borde».
6. **Número leptónico** (solo trialidad): orden menor de Q L d, L L e y L H_u para los L que no son el H_d, y de L H_u N y N N. Son cotas inferiores del orden, no tamaños. Digo qué orden haría falta para los límites medidos con m_S = 3 TeV y con el m_S del punto 5. *Avisa*, no elimina:
   un vacío concreto puede prohibir lo que las reglas permiten.
7. **¿Es especial?** 1000 contenidos inventados por contenido, semilla 7160, 11 a 18 pares, tipos y órdenes sorteados de las listas propias, un lazo. Más del 10 % igual de bien: no distingue.

**Veredicto por contenido.** *Sobrevive* si pasa 3 y 4, y 5 coincide. *Sobrevive a medias* si pasa 4 con una hipótesis que digo. *No pasa* en otro caso. Vale para una torsión y hasta seis vevs; no dice que exista un vacío.
**No se mira:** F = 0, vacíos concretos (a2cubed-alist-walk), hexalidad (wide-hexality), comprobación de los espectros (wide-check: si halla un error, paro y lo digo).
