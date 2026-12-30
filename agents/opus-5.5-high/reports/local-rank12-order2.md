# Desplazamientos extra de orden 2 en las redes de rango 12 y 10, y el marco E3A

> **Nota del 30 de diciembre de 2026, integración 76.** R6494, y con ella R6495, quedan **sin confirmar**: la cuenta de fuerzas usa un corte del tamaño del error (R12668). No quiere decir que sean falsas.

Tarea `rank12-order2`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Partida: model/opus-5.5-high 3d21d9d5.

## Respuesta

- **En rango 12 y 10, no** (*numerical*; completo para un δ sobre las once redes; en el cierre, las redes se identifican por invariantes). Fuera de SU(5) salen 0, 2, 4 u 8 familias completas, nunca tres.
- **En las vecinas de rango 18, sí** (*numerical*, muestra). Un δ de orden 2 puede sacar raíces nuevas; ahí color y débil de nivel 2 solo caben como diagonal de
  dos factores de nivel 1, y hay lecturas con exactamente tres familias netas, N = 1, sin taquiones y sin exóticos netos. De 224 estudiadas, **15 llegan a
  SU(3)×SU(2)×U(1) justo, con todas las D a cero**. Llevan de 22 a 41 parejas de sobra. F = 0 no se ha mirado.
- **El marco E3A no da redes nuevas de rango 12 o 10** (*numerical*, muestra de 1 de cada 9 partes gauge).

## Resultados

**1. Todo δ de orden 2 es gauge** (*symbolic*). H = N/(1−θ)Γ tiene orden D₁², impar en las once redes; así que H no tiene puntos de orden 2 y δ = c·i/2, con c en la red
invariante I y c·c ≡ 0 mod 4.

**2. Un paso** (*numerical*, completo). 147 órbitas de δ: 111 dan rango 12 o 10 y 36 dan rango 18. Las 111 son 28 redes distintas, 17 de ellas nuevas (todas de rango 12). «Distintas» quiere
decir con invariantes distintos; no se ha buscado un isomorfismo. Leí todos los h de orden 6 con nivel ajustado. Tres familias solo salen dentro de SU(5).

**3. Cierre** (*numerical*; redes identificadas por invariantes, y sin seguir las de rango 18). Repitiendo δ de orden 2 se cierra en 38 redes. Las 10 nuevas (det 64 o 576) solo dan 0 familias fuera de SU(5).

**4. Lecturas diagonales en rango 12 y 10** (*numerical*). En las 38 redes, todos los h: solo 0 familias, ningún acierto.

**5. Rango 18: tres familias** (*numerical*, muestra). 200 h al azar en cada una de las 16 clases (por det y número de raíces): 1467 lecturas con tres familias netas, y todas las clases
tienen alguna. Estudié 224, de 74 h:

| Red (det, raíces, raíces fijas) | aciertos que llegan al Modelo Estándar | parejas de sobra | Q uᶜ H_u |
|---|---|---|---|
| E4B 64, 216, 72 | 0, 4, 5, 8, 12, 31, 33, 40, 42 | 33 a 41 | en 5 y 12 |
| E4B 576, 108, 72 (nº 4) | 16, 18, 20, 22 | 22 a 24 | no |
| E4A 768, 216, 24 | 40 | 37 | no |
| E4A 6912, 90, 6 (nº 5) | 3 | 28 | sí (T2 T2 T2) |

Son 6 h y 8 contenidos distintos. En 35 de las otras 209 hay raíces de nivel 3, que mi programa de rotura no trata; las 174 restantes se quedan en un grupo mayor (de
dimensión 15 a 48) aun con todos los singletes encendidos. Q uᶜ H_u se mira por cargas y momento H: es una condición necesaria. En 5 y 12 `rank12-check` confirma que existe.

**6. Fuerzas** (*numerical*, un bucle, sin umbrales de cuerda; [datos](../data/rank12_order2_forces.json)). Con todas las parejas en M_s el fallo es 3.59 en 1/α en los 8 contenidos. Ponerles
una masa común casi no ayuda (3.53 a 3.59). El encaje exacto pide **dos tipos de pareja ligeros a la vez**, por ejemplo {Q, octete} o {d, triplete}. En 5 y 12 bastan
[dos copias ajustadas](../data/rank12_order2_copies.json) (el octete y un triplete hacia 2·10¹² GeV); con masas al azar entre M_s/30 y M_s, el fallo típico es 4.6 y no baja de 1 en 20000 tiradas.
**Es posible, no predicho.**

**7. E3A** (*numerical*, muestra). Las 40 clases de H[3] salvo signo, con 81 de las 729 partes gauge cada una (3240 de 29160; 1071 con nivel ajustado). La primera clase, además, entera. Salen
rangos 14, 10, 8 y 6. Las de rango 14 son de det 768; en rango 8 y 6 no caben color, débil y F.
Los 30 representantes de rango 10 tienen los mismos invariantes que cuatro de las cinco redes E4A conocidas: **ningún tipo nuevo de rango 12 o 10**.

**8. R6443 no se usó**: pide rango 14 y det 768. Aquí se contó todo.

## Validación

- Motor modular exacto contra cuenta de vectores, sector a sector: diferencia 0 en 21 de las 23 redes de rango 12 de un paso (faltan las de 54 y 60 raíces), con un h al azar en cada una, y en 2 de las 5 de
  rango 10 (det 768 y la de 162 raíces). Las otras tres de rango 10 las corté: cada una cuesta más de un cuarto de hora, y son redes de partida ya leídas en `quotient-three`.
- En las 224 lecturas de rango 18: diferencia 0, N = 1, 0 taquiones, 18 vectores neutros y Green–Schwarz correcto. Las constantes de la cuenta se fijaron en el primer modelo (sale 1 opción
  de 72) y se confirmaron en los demás.
- Con otro código (`rank12-check`, 0f6abb10): lecturas 0, 4, 5, 8 y 12. **Las otras 10 no tienen segunda comprobación independiente.**
- **Sin fiarse de los invariantes**: releí los 111 casos de rango 12 o 10, uno a uno. Ningún acierto, y fuera de SU(5) siguen saliendo solo 0, 2, 4 y 8. En 27 de los 28 grupos la lectura
  coincide entera. En el otro (det 64, 216 y 72 raíces) uno de los tres casos lista 39 órbitas de h en vez de 37, con los mismos números de familias. Mi lista puede repetir órbitas, así que
  no sé si es otra red; por si acaso le pasé aparte la lectura diagonal (0 familias) y sus vecinas (todas conocidas).

## Criterio, punto por punto

1. Conjunto: cumplido en (a); (b) es muestra. 2. Filtro: no se usó. 3. Validación: cumplida, **salvo** dos redes de rango 12, tres de rango 10 y las 10 nuevas del cierre, que no pasaron por el motor.
4. Acierto: ninguno en rango 12 o 10. 5. Negativo: arriba. 6. Rango verdadero: 111 casos bien; 36 suben a 18. 7. Hecho, también en el cierre. 8. Muestra de 200 por clase. 9. Lo cumplen 15 lecturas de 224.

## Lo que NO se demuestra

- Que las 15 lecturas sean vacíos: falta F = 0. Tampoco se han mirado masas de las parejas, protón, ni si el acoplo cúbico sobrevive en un punto D-plano cualquiera (en 5 y 12, por
  `rank12-check`, casi todo el uᶜ se pierde en un punto genérico y se conserva en uno especial).
- Nada sobre los h de rango 18 fuera de la muestra, ni sobre las redes de rango 18 que salen en el segundo paso del cierre.
- Que E3A no tenga otra red: es una muestra.
- Que 28 y 38 sean clases de isomorfismo: son clases por invariantes, así que son cotas inferiores. En el cierre, una red con invariantes repetidos no se leyó aparte.

## Contradicciones

Ninguna. R6363 sigue en pie: sus once redes no tienen raíces ocultas de rango 18. R6443 no se toca.

## Propuestas para el registro

- **R6490** (*symbolic*): Every order-2 shift commuting with the twist on the eleven rank-12 and rank-10 quotient-three lattices is a pure gauge shift.
- **R6491** (*numerical*): The order-2 neighbours of these lattices, closed under repetition, form at least 38 rank-12 or rank-10 classes, none with three complete families outside SU(5).
- **R6492** (*numerical*): 36 of the 147 order-2 shift orbits produce rank-18 lattices where level-2 colour and weak are only diagonal.
- **R6493** (*numerical*): In a sample of 200 shifts per class, all 16 rank-18 classes contain N = 1 readings with exactly three net families.
- **R6494** (*numerical*): Fifteen of 224 studied readings break to exactly the Standard Model group at D = 0, with 22 to 41 vector-like pairs; F = 0 is open.
- **R6495** (*numerical*): At one loop these contents miss unification by 3.59 with all pairs at the string scale and need two light pair types for an exact fit.
- **R6496** (*numerical*): Sampled order-3 shifts of frame E3A give no new rank-12 or rank-10 lattice type.

## Siguiente paso exacto

Pasar por el código de `rank12-check` el acierto 18 de E4B 576/108/72 (nº 4), el de menos parejas, y el 3 de E4A 6912/90/6 (nº 5), el único de los nuevos con Q uᶜ H_u; si aguantan, buscar F = 0 en el segundo.

## Cómo repetirlo

En `agents/opus-5.5-high/scripts`: `rank12_order2.py one | check | closure | e3a | e3a-compare`, `rank12_diag.py scan`, `rank12_high.py fit | sample`, `rank12_break.py`, `rank12_forces.py`, `rank12_copies.py`. Un proceso,
menos de 200 MB. Datos: [rank12_order2.json](../data/rank12_order2.json) («hits studied»: h en unidades de 1/6 sobre la base de I′, F y raíces) y
[rank12_order2_hits.jsonl](../data/rank12_order2_hits.jsonl) (los 1467).

## Criterio de aceptación (escrito y subido antes de calcular)

**Pregunta.** ¿Hay exactamente tres familias completas, con N = 1, fuera de SU(5), sin taquiones y sin color neto de más?

**Lectura.** Color A₂ y débil A₁ de nivel 2, F en la red invariante con F² = 4, F·(a, b, w) = (1, 0, 1) y F·h entero: k = (2, 2, 10/3) y cargas
enteras. «Fuera de SU(5)» es que las raíces dentro del espacio de a, b, w, F son solo las 8 de color y débil.

1. **Conjunto.** (a) Las once redes de `quotient_three_rank12.TYPES`, con cada desplazamiento δ de orden 2 que conmuta con θ, y después todos los h de
   orden 6 y nivel ajustado. (b) El marco E3A con un desplazamiento de orden 3 que mueve puntos fijos; si da redes nuevas de rango 12 o 10,
   lo mismo que en (a). Se dirá qué parte es completa y qué parte es muestra, con números.
2. **Filtro de R6443** (solo k_P impar puede dar tres). Pide Z6-I, N = 1 y det 768 en rango 14. Antes de usarlo se mira si aquí se cumplen
   las hipótesis. Si no se cumplen, no se usa: se cuenta todo y se dice si la regularidad se ve o no.
3. **Validación antes de creer una cuenta.** La cuenta de vectores y el motor modular exacto tienen que coincidir, carga a carga y sector a sector,
   en al menos un h de cada clase de red (det, raíces) que cambie las multiplicidades, y en cinco modelos o más en total. Diferencia admitida: cero.
4. **Acierto.** Tres Q, u, d, L, e netos, ningún otro neto con carga del Modelo Estándar, fuera de SU(5), confirmado por el motor exacto. Entonces:
   espectro completo, Green–Schwarz, bosones de gauge neutros, y fuerzas a un bucle con el contenido real. Nada más.
5. **Final negativo.** El conjunto exacto de 1, y qué números de familias salen.

Memoria: un proceso, 200 MB como mucho.

**Ampliación (24 de diciembre, tras reanudar; escrita y subida antes de calcularla).** `index-audit` ha visto que en det 192 un negativo cayó porque color y débil
solo se buscaban en raíces de nivel 2. También valen como diagonal de dos factores de nivel 1 (toda inmersión de índice 2 de SU(3) o SU(2) en un grupo de
nivel 1 es así). El punto 1 tiene ese mismo hueco. Se añade:

6. *Rango verdadero*: ningún bosón de gauge neutro bajo el Cartan de rango dim I.
7. *Lecturas diagonales*: todos los h de las redes de rango 12 y 10, con color, débil o los dos como diagonal, una por órbita de Weyl. Cada mitad conmuta con
   la hipercarga; F ∈ I, F² = 4, F·h entero.
8. *Redes de rango 18 que salen con δ*: ahí solo cabe la diagonal. Los h no caben en una lista: si se cuentan, será una muestra y se dirá su tamaño.
9. *Acierto*: tres familias netas exactas, ningún exótico neto, un campo sin masa neutro bajo el Modelo Estándar que une las mitades, motor exacto igual a la
   cuenta y D = 0 (todas las D, con el término de Fayet–Iliopoulos) con solo 12 generadores sin romper. F = 0 no se mira.

**Tamaño de la muestra de roturas (fijado antes de seguir).** En cada clase de red de rango 18, los 4 primeros h de la muestra de 200 que tengan un acierto, y hasta 4 lecturas de
cada uno. En las dos de det 3, los 12 primeros h. Prueba añadida a cada lectura: si las cargas y los sectores permiten un término cúbico Q uᶜ H_u (condición
necesaria, no suficiente).
