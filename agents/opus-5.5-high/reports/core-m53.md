**Decisión en 4D que cambia: M53 no pasa a ser la candidata de la línea. No cae por la carga 1/2, que sí puede hacerse pesada. Cae porque le sobra una fuerza de largo alcance, B − L, que ninguna de sus partículas sin masa puede apagar. Lo mismo, con esa fuerza u otra parecida, les pasa a las 44 clases con k_Y = 5/3 que cumplen Cero.**

> **Nota del 30 de diciembre de 2026, integración 68.** Las clases 2, 6, 29 y 30 a 17/3 (R11646) se quedan sin fuerzas de más **solo contando cargas**, con todos los campos neutros encendidos. Eso cuesta energía. Con D = 0 les quedan 2 o 3 fuerzas, una de ellas anómala (R11828). Y R11645 vale para hipercargas hechas de fuerzas de tipo U(1) (R11713).

# core-m53: ¿es M53 nuestra cuerda?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11640 a R11653, solo propuestas. Rama `opus-5.5-high/core-m53`. Un autor, sin revisar, a nivel árbol. Programa: [core_m53.py](../scripts/core_m53.py); salida: [core_m53.txt](../data/core_m53.txt).

## 1. En una página

**De dónde venimos.** M53 es la primera cuerda que cumple la ley en su versión A, tiene tres familias y da a la hipercarga el peso correcto, k_Y = 5/3. Le sobraban 116 fermiones de carga eléctrica ±1/2 que nadie ha visto. La pregunta era si alguno queda ligero siempre.

**Paso 1. La cuerda está bien contada.** Un segundo programa, con números enteros y sin la fórmula habitual de las fases, da los mismos 328 fermiones, uno a uno.

**Paso 2. Cómo gana masa un fermión aquí.** Dos fermiones se unen a través de campos neutros encendidos. Cuantos más campos hacen falta, más pequeña es la masa. Cada interacción tiene que cuadrar cuatro cuentas: cargas, sector, punto fijo y giro del lado derecho.

| Campos en la interacción | Fermiones de carga 1/2 que pueden ser pesados, de 116 |
|---|---|
| 3 | 96 |
| 4 | 96: ninguna interacción de 4 campos está permitida |
| 5 | 104 |
| 7 | **116** |

**Paso 3. Entonces la carga 1/2 no mata a M53.** Ninguna simetría la protege. Los últimos 12, seis parejas de dobletes débiles, necesitan siete campos.

**Paso 4. Lo que sí la mata: una fuerza de más.** M53 nace con doce fuerzas como el electromagnetismo. Hay que apagar once y dejar una, la hipercarga. Una fuerza se apaga encendiendo un campo que la note.

1. Enciendo todos los campos neutros que tiene la cuerda, los 81.
2. Se apagan nueve fuerzas. Quedan tres: la hipercarga, otra que solo notan partículas extra, y una tercera.
3. La tercera es **B − L**: número bariónico menos número leptónico. Vale 1/3 en los quarks, −1 en los leptones y 0 en el Higgs.
4. Los escalares que notan B − L tienen todos color o carga eléctrica ±1/2. Encenderlos rompería el color o el electromagnetismo.

Un fotón de B − L sin masa lo notarían los neutrones. Dos trozos de materia neutra se repelerían con una fuerza unas 10³⁵ veces mayor que su gravedad. *Estimación a mano.* Eso no ocurre.

**Paso 5. No es mala suerte de M53.** He mirado las 464 lecturas con k_Y = 5/3, en sus 44 clases. En todas queda al menos una fuerza de más que actúa sobre los quarks u y d y sobre el electrón.

**Paso 6. Y las masas de los quarks salen mal a primer orden.** Con un solo Higgs ligero, si el bottom es mucho más ligero que el top, el charm pesa casi lo mismo que el top.

**Qué añade a la ley 26 → 10 → 4.** Nada a la cuenta. Quita la prueba de que la frase Cero y nuestras fuerzas caben juntas: con k_Y = 5/3 cabían las tres familias y el peso de la hipercarga, pero no *solo* nuestras fuerzas.

| | Qué |
|---|---|
| **Impuesto** | las cinco frases de la versión A; las dos líneas; el sitio de color, débil e hipercarga; todos los campos neutros encendidos, sin comprobar que eso sea un mínimo |
| **Observado y usado** | cargas de las partículas; tres familias; no hay otra fuerza de largo alcance sobre la materia; m_b ≪ m_t y m_c ≪ m_t |
| **Deducido** | nada de 4 campos si se cumple Cero; 96, 104 y 116 fermiones pesados con 3, 5 y 7 campos; B − L sin apagar; m_c ≈ m_t si m_b ≪ m_t, a primer orden |
| **Contraejemplo que lo tumbaría** | un escalar sin masa, neutro, sin color y con B − L distinto de cero. En M53 no hay ninguno: lista completa |

**Veredicto: M53, apartada.** Lo primero que falla es el fotón de B − L.

## 2. La segunda vía

*Numérico, exacto en enteros.*

1. Dos operaciones separadas, el signo y el tercio, en vez de una de orden seis.
2. Las redes E₈ se enumeran directamente, en unidades de 1/12.
3. El vacío de cada clase girada puede llevar una fase. No la tomo de la fórmula. Pruebo las 27 × 512 combinaciones y pido que no haya anomalías. **Queda una sola.**
4. Con ella: 328 fermiones de Weyl, 195 escalares complejos con carga, 26 bosones de fuerza. Coinciden sector a sector y carga a carga con el primer programa.
5. Las 36 clases giradas empiezan en 0 por la izquierda. **Cero se cumple en todos los puntos fijos.**
6. k_Y = 2 × (3 + 9 + 18) ÷ 36 = 5/3.

| Q | u | d | L | e | carga ±1/2 |
|---|---|---|---|---|---|
| 4 − 1 | 3 | 3 | 3 + pareja oculta | 3 | 92 solteros y 24 en 12 dobletes: 116 |

## 3. Las masas de la carga 1/2

**Las reglas.** Para fermión × fermión × n escalares:

- Las 16 cargas suman cero.
- Los sectores suman 0 módulo 6 y los puntos fijos 0 módulo 3 en cada plano.
- Los giros del lado derecho suman cero, salvo cambios de 3 en 3 en cada plano. Hay n − 1 cambios de una unidad disponibles.

**Por qué no hay términos de 4 campos.** *Simbólico.* Con 4 campos hay un solo cambio disponible, y hace falta que sean cero o al menos tres. Un oscilador a la izquierda lo permitiría, pero si ninguna clase girada empieza bajo cero esos estados ya tienen masa. Con 5 campos los dos cambios se compensan. Con 6 podrían ser tres de golpe; aquí no llenan ningún sitio nuevo de estos fermiones.

**Los rangos.**

| Hasta | Solteros (46 parejas) | Dobletes (12) | Pesados |
|---|---|---|---|
| 3 campos | 42 | 6 | 96 |
| 5 campos | 46 | 6 | 104 |
| 7 campos | 46 | 12 | 116 |

Es el rango máximo para coeficientes genéricos que respetan las reglas. En los dobletes he impuesto que la matriz es antisimétrica, como pide la fuerza débil. *Los coeficientes no están calculados: que un término esté permitido no dice cuánto vale.*

**Qué hay que encender.** Bastan 11 campos: 4 del sector sin girar y 7 de puntos fijos. No he probado que sea el mínimo. Ninguno lleva color, fuerza débil ni hipercarga, así que esas fuerzas quedan intactas. Apagan 8 de las 12 fuerzas de tipo U(1).

**Efecto sobre la materia conocida, con todos encendidos:**

- La Q que sobra gana masa con su pareja a primer orden. La pareja extra de L, con cinco campos.
- Las tres familias netas no pueden desaparecer.
- **El Higgs no está protegido.** Seis dobletes, y nada prohíbe sus masas. Que quede uno ligero es suposición.

## 4. B − L

**La cuenta exacta.** En las 16 coordenadas de E₈ × E₈,

        12 × (B − L) = (6, −6, 2, 2, 2, 6, −6, −6 ; 6, −6, −6, −6, −6, −6, 6, −6)

Multiplicar este vector por las cargas de cada campo da:

| Campo | B − L |
|---|---|
| Q; u y d (antiquarks) | 1/3; −1/3 |
| L; e (antielectrón) | −1; +1 |
| Los seis Higgs | 0 |
| 25 y 22 fermiones neutros | +1 y −1: tres netos, los neutrinos diestros |
| **Los 162 escalares neutros (81 y sus antipartículas)** | **0** |
| Escalares solteros de carga ±1/2 | ±1 |
| Tripletes de color de carga entera; de carga fraccionaria | ±2/3; ±1/3 |

1. La cuerda tiene neutrinos diestros, que notan B − L. No tiene ningún escalar sin masa con sus cargas, que es lo que haría falta.
2. No tiene anomalía. El mecanismo que da masa a una fuerza anómala no actúa sobre ella.
3. Mezclarla con la hipercarga no ayuda. Encender un soltero de carga 1/2 deja viva la combinación Y − (B − L)/2. En ella Q tiene carga 0 en vez de 1/6.

**Lo que no excluyo.** Que se rompa por una partícula compuesta o por un campo con masa de cuerda. El SU(2) oculto no parece capaz: con toda su materia no se hace fuerte, y sin ella lo hace hacia 1 GeV. *Estimación a un lazo.*

**Las hermanas.** Misma pregunta en todas las lecturas guardadas con tres familias que cumplen Cero. Aquí incluyo también los escalares que rompen fuerzas ocultas.

| k_Y | Lecturas | Fuerzas de más | ¿Actúan sobre u, d y e? |
|---|---|---|---|
| 5/3 | 464, en 44 clases | de 1 a 7, nunca 0 | **sí, siempre** |
| 8/3 | 48, clases 28 y 31 | 1 | sí |
| 17/3 | 403 | de 0 a 3 | sí, salvo en 6 lecturas |

- En 346 de las 464 de 5/3, B − L exacta es una de las que quedan. En las otras actúa una parecida.
- Ninguna de 5/3 ni de 8/3 es anómala.
- Solo las clases 2, 6, 29 y 30 apagan todo, con k_Y = 17/3. En otras 59 lecturas de 17/3 la única que sobra puede ser la anómala, que gana masa sola. *No lo he seguido.*

No tengo una razón a mano para que ocurra siempre con 5/3.

## 5. Las demás preguntas de primer orden

**Quarks.** Hay término directo para los tres up y los tres down. Todos valen lo mismo, la fuerza de gauge. Eso permite una cuenta cerrada:

1. El Higgs ligero es una mezcla de los seis: tres que llamo x y tres que llamo y.
2. Las cuatro Q dan up = [ε(x); y] y down = [ε(y*); x*]. Aquí ε(x) es la matriz antisimétrica de x: dos masas iguales a |x| y una cero.
3. Una combinación de las cuatro Q se va con la pareja pesada. Llamo α a la parte que las tres primeras Q tienen en ella.
4. La masa mayor de tipo down es del orden de |y| o mayor, y también de α|x| o mayor.
5. Si m_b ≪ m_t, entonces |y| y α son pequeños. Queda up ≈ ε(x), con dos masas iguales: **m_c ≈ m_t**.
6. Lo natural aquí es α ≈ 1, porque la pareja pesada toca a primer orden solo a las tres primeras. Entonces m_b ≈ m_t. Tampoco sirve.

*Simbólico, con comprobación numérica:* con m_b/m_t ≤ 0,03, el m_c/m_t más pequeño encontrado es 0,999. Interacciones con más campos podrían corregirlo, pero tendrían que ser tan grandes como las directas.

**Electrón.** Su primera interacción posible lleva 8 campos: L, e, el Higgs y cinco neutros. Vale para los tres leptones cargados. El tau, unas 100 veces más ligero que el top, pediría campos encendidos de casi la escala de la cuerda: 0,4⁵ ≈ 0,01.

**Protón.**

1. Ninguna interacción de cuatro fermiones que lo desintegre existe sin campos encendidos.
2. La primera, Q Q ū ē, necesita cuatro. Las otras tres, más de cuatro. Con más, todas están permitidas: no hay protección exacta.
3. Los seis tripletes escalares de carga entera sí tienen interacciones directas con Q Q, Q L y u d, pero ninguno une a primer orden Q Q con Q L. Su masa no está calculada.

*Argumento físico:* si esos tripletes pesan cerca de la escala de la cuerda, el protón no es lo que descarta a M53.

**Taquión.** Las líneas están en los planos 1 y 2. En unidades en que el punto SU(3) vale 1:

- Seguro: L² mayor que 1,244 en los planos 1 y 2, cualquier campo B.
- El plano 3 no tiene línea y admite cualquier tamaño.
- Por debajo de 1,244 aparece un taquión para algún valor de B.

*Simbólico en el umbral; es una condición sobre el toro, no sobre los campos cargados encendidos, que no he mirado.*

## 6. Las clases con toda carga 1/2 atada (28 y 31, k_Y = 8/3)

k_Y es 1/α de la hipercarga dividido entre 1/α de la fuerza débil. Con las partículas conocidas sale 1,3 a la escala de la cuerda. Para llegar a 2,7 hay que bajar 1/α débil a la mitad sin tocar la hipercarga, o sea, añadir muchos dobletes débiles sin hipercarga. Pero color y débil tienen que coincidir allí, así que hace falta otra tanta materia con color. Estas clases tienen poca de las dos. La materia que les sobra lleva sobre todo hipercarga, y esa empuja en sentido contrario. Por eso su máximo es 1,9 (R11548). Además conservan una fuerza de más sobre todos los quarks y leptones. **Apartadas.**

## 7. Correcciones y límites

- **R11544 (`core-hyper`):** sigue siendo cierto lo que dice, pero le falta una condición. Con k_Y = 5/3 y Cero no quedan *solo* las fuerzas conocidas.
- **R11547:** «como mucho 96 de 116» vale a primer orden. Con siete campos son los 116.
- **`core-hyper`, «lo primero que falla»:** no es la carga 1/2.
- Permitido no es calculado. No conozco los coeficientes de 5 y 7 campos ni el potencial de los escalares. Tampoco el tamaño real de esas masas: la carga 1/2 más ligera sería mucho más ligera que la cuerda y seguiría siendo estable.
- «Fuerza de más» supone que solo se encienden escalares sin masa a nivel árbol.
- La lista es la de `core-hyper`: hijas de M50 con una o dos líneas, y solo las hipercargas guardadas. Tres líneas quedan fuera.
- La comparación con la gravedad usa α de B − L ≈ 1/300, la de la cuerda, y la masa del neutrón.
- Ejecutado: `core_m53.py all` y `ruff`. Ni pytest ni Lean. No cito fuentes externas nuevas.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11640 | Second route for M53 (two operations, vacuum phases fixed by anomaly cancellation, one solution of 13824): same 328 Weyl fermions and 195 charged complex scalars, every turned class starts at zero, k_Y = 5/3, 116 half-charged fermions | numerical, exact integers |
| R11641 | In a Z3 daughter of M50 with nothing turned below zero on the left no massless state carries a left oscillator, so fermion fermion scalar scalar terms vanish by the plane rotations | symbolic; exceptions: moduli of the torus |
| R11642 | M53: generic rank of the half-charged mass matrix allowed by all selection rules: 96, 96, 104, 104, 116 of 116 with up to 3, 4, 5, 6, 7 fields; no unbroken symmetry protects any | numerical upper bound, coefficients not computed |
| R11643 | Eleven neutral fields without colour, weak force or hypercharge suffice for the 116 with at most seven fields | numerical, not proved minimal |
| R11644 | M53 keeps B - L unbroken: all 162 massless neutral scalar states have B - L = 0, and every massless scalar with B - L has colour or electric charge 1/2 modulo 1; B - L is free of anomaly | numerical, complete list; vector given |
| R11645 | All 464 readings (44 classes) with nothing turned below zero, three families and k_Y = 5/3 keep at least one extra non-anomalous U(1) acting on u, d and e when every massless neutral scalar is on; B - L is among them in 346 | numerical, complete over the stored list |
| R11646 | The same holds for the 48 stored readings with k_Y = 8/3 (classes 28, 31); with k_Y = 17/3 classes 2, 6, 29 and 30 keep none | numerical |
| R11647 | M53, first order, one light Higgs: m_b << m_t implies m_c = m_t up to corrections of that order | symbolic; checked numerically |
| R11648 | M53: charged lepton masses first appear with eight fields | numerical, selection rules |
| R11649 | M53: no four-fermion proton decay operator without neutral fields; the first needs four; none is forbidden at every order | numerical, selection rules |
| R11650 | M53: no tachyon from windings, for any B, when L^2 > 1.244 (SU(3) point = 1) in the two planes that carry lines; the third plane is free | symbolic threshold, numerical norms |
| R11651 | M53 is set aside: first failure, a massless B - L force on ordinary matter | conclusion from R11644, tree level |
| R11652 | SCOPE of R11544: k_Y = 5/3 and three families, but never only the known forces | correction |
| R11653 | SCOPE of R11547: 96 of 116 is the first-order number only | correction |

R11654 a R11659 quedan libres.

**Mapa.** M53: **apartada**, le queda sin apagar la fuerza B − L. Clases 28 y 31 (8/3): **apartadas**, las fuerzas no cuadran y sobra una. Las otras 43 clases con 5/3: **apartadas**, siempre sobra una fuerza sobre quarks y electrón.

**Siguiente paso.** Añadir esta criba al principio de cualquier búsqueda: *¿hay un escalar neutro sin masa que note B − L?* Es barata, unos segundos por cuerda. Con ella, volver a las cuerdas de la versión B que ya apagan todo a nivel de cargas (M51, M43), o mirar tres líneas de M50 pidiendo desde el principio que solo queden nuestras fuerzas.

## Nota al integrar (30 de diciembre, integración 66)

- Se ha repetido `core_m53.py all`: misma salida. La prueba rehace el valor de B − L de las partículas conocidas y los recuentos guardados.
- **Signo.** El vector de B − L va con las cargas de mano contraria: aquí 6Y es menos la de `core-hyper`. Con el mismo criterio, B − L · Y = 2/3.
- La criba «¿queda una fuerza de más sobre la materia?» no se ha pasado aquí a M54 ni a M55. En M55 queda un U(1) además de la hipercarga (R11589), y no se ha mirado sobre qué actúa.

## Nota al integrar (30 de diciembre, integración 67)

- La criba se ha pasado a M55, que falla (R11680), y a M54, que la pasa con D = 0 entero (`core-forces`, R11726).
- La carga B − L no es demasiado grande para un estado ligero (R11728). Con el escalar compañero de cada fermión neutro, M53 se libraría de la fuerza (R11725).
- `left_over` vale con todos los escalares encendidos. Con una paridad cuenta de menos: hay que usar D = 0 del grupo entero.
