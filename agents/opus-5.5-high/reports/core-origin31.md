**Eslabón de la ley que decide:** el puente entre los cuatro planos y la materia. Pregunta si «tres planos y el espacio» y «tres colores y el leptón» son el mismo 3 + 1.
**Se impone:** D = 4, un giro derecho que mueve los tres planos internos y conserva una supersimetría. En la prueba sin supersimetría, además, el signo h que la quita.
**Se deduce:** el cuarto elemento del lado derecho es la supercarga que queda, no el espacio. En ese sitio no cabe materia con mano, así que el leptón no puede ser su pareja.
**Resultado que justifica cerrar:** 956 campos de materia ocupan ese sitio en 23 cuerdas sin supersimetría, y los 956 tienen pareja opuesta. **Línea cerrada: solo la misma matemática.**

# core-origin31: ¿tienen un origen común los dos 3 + 1?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14020 a R14028, solo propuestas. Un autor, sin revisar. Código: [core_origin31.py](../scripts/core_origin31.py). Salida: [core_origin31.txt](../data/core_origin31.txt).

## 1. En una página

**La pregunta.** Nuestro universo tiene dos «3 + 1». Uno es de sitio: tres planos internos y el plano del espacio, donde viven las dos traslaciones. Otro es de carga: tres colores y el leptón, que Pati y Salam trataron como cuarto color. ¿Son el mismo?

**Respuesta corta.** No. Comparten una cuenta, no un origen.

**Paso 1. La cuenta que comparten.** Un fermión se escribe con un signo por plano. Con tres planos hay 2 × 2 × 2 = 8 combinaciones. La mitad, 4, tiene un número par de signos menos:
- (+ + +): una, con los tres signos iguales.
- (+ − −), (− + −), (− − +): tres.

Eso es 4 = 1 + 3. Con tres colores en vez de tres planos sale igual: el leptón es la de signos iguales y el quark las otras tres.

**Paso 2. Quién es el «uno» en cada lado.**
- A la izquierda, el uno es el **leptón**.
- A la derecha, el uno es la **supercarga** que el giro conserva. El plano del espacio no es ninguno de los cuatro: solo pone la mano, izquierda o derecha.

**Paso 3. La carga que los distingue.** Se suman los tres signos, cada uno de valor ½:
- el uno: ½ + ½ + ½ = 3/2
- los tres: ½ − ½ − ½ = −½

En colores, esa suma es B − L (número bariónico menos leptónico), salvo un factor: −1 para el leptón y +1/3 para el quark. La razón es la misma, −3 a 1.

**Paso 4. La prueba.** Si el parecido fuera físico, el leptón iría con 3/2 y el quark con −½. No ocurre. Con supersimetría, el sitio 3/2 es solo de las parejas de las fuerzas. Toda la materia, **quarks y leptones por igual**, va en −½.

**Paso 5. Por qué no se arregla quitando la supersimetría.** Entonces sí entra materia en 3/2. Pero el giro no toca ese sitio, y por eso cada carga entra junto con la opuesta. Esa materia no distingue izquierda de derecha. El electrón sí la distingue.

**Qué queda.** Una regla útil: *la materia con mano está siempre en el «tres» del lado derecho, nunca en el «uno»*. No dice por qué hay tres colores.

**Confianza.** Pasos 1 a 3, cálculo exacto. Paso 4, exacto en los nueve giros posibles, y conocido en la bibliografía para el caso general. Paso 5, demostración corta para esta clase y comprobado en 23 cuerdas.

## 2. Lo que ya estaba decidido

1. En M56 los tres planos y uno piden cuatro bloques de la red; tres colores y leptón caben en uno (R12340 a R12349).
2. El giro que define los cuatro planos dejaría solo 2 de los 8 gluones en M56 (mismo informe).
3. El sexto de la carga del quark y el sexto del giro no están obligados a ser la misma operación (R13700 a R13712).
4. La trialidad es un cambio de descripción, no una operación de la cuerda (R10740 a R10750).
5. El mapa bosónico manda el espacio de D dimensiones a SO(D + 6); en D = 4, SO(10) (R8460).
6. «Materia con mano que viola C» y «representaciones complejas» son la misma frase (R8461).
7. M1, T3 y SU(3)⁷ no contienen esa copia (R8464, R8465).
8. Con tres planos internos, fuerza, materia y antimateria tienen por primera vez carga interna distinta (core-gauge2d).
9. Los D/2 + 1 sitios se usan dos veces, sin ligar 1/6 con 1/72 y 1/144 (core-places).
10. Quedaba abierto si otra cuerda podía dar una causa común. Es lo que se mira aquí.

## 3. Lado derecho

Hay tres SU(4) que contienen el SU(3) de los tres planos internos. Se distinguen por la dirección que dejan fuera.

| dirección que queda fuera | qué es | dónde se ve 6 + 1 + 1 | dónde se ve 4 + 4 |
|---|---|---|---|
| el signo del espacio | la mano | vector | las dos clases de fermión |
| (+,+,+,+)/2 | la supercarga que queda | fermiones de una clase | vector y la otra clase |
| (−,+,+,+)/2 | fermión de la otra clase | fermiones de la otra clase | vector y la primera |

- **«Tres planos y el espacio» como cuatro objetos** es el SU(4) de la segunda fila, que actúa sobre los planos.
- **«4 = 3 + 1» de signos**, el que se parece a Pati y Salam, es el de la primera fila. Ahí el espacio está fuera del 4.
- La trialidad lleva uno a otro como grupos. No es una simetría de la cuerda girada, porque cambia vectores por fermiones.

**Barrido de los nueve giros cíclicos con una supercarga y tres planos movidos.** Sin girar: una entrada 3/2 y tres −½ por mano. En todos los sectores que mueven los tres planos, y en los que dejan uno quieto: solo −½ para la mano positiva y +½ para la negativa.

## 4. Lado izquierdo

El mapa bosónico cambia las dos direcciones transversales por SO(10) × E8 a nivel uno. Las matrices S y T coinciden exactamente tras intercambiar la clase trivial con la vectorial y poner un signo menos en los fermiones.

Un plano se convierte en cinco: tres de color y dos de fuerza débil. **El signo del espacio pasa a ser el producto de los cinco signos.** No es la dirección del leptón ni la fuerza débil. Es la mano de la familia entera:

| mano | leptón | quark |
|---|---|---|
| 16 | doblete (2) y singletes (2) | doblete (6) y singletes (6) |
| 16 barra | los opuestos | los opuestos |

El mapa solo es físico en una cuerda que contenga la copia. M1 no la contiene. Esta consecuencia cambia con la cuerda, así que no se usa.

## 5. Energías

Cada plano derecho empieza en −1/8. Son dos bosones, −1/24 cada uno, y dos fermiones, −1/48 cada uno.

Con un tercio de vuelta:
- bosón: −1/24 pasa a +1/72. Dos hacen 1/36.
- fermión: −1/48 pasa a +1/144. Dos hacen 1/72.
- el plano: 1/36 + 1/72 = 1/24.

En general, un plano que gira t (entre 0 y ½) empieza en −1/8 + t/2.

| enunciado | ¿cierto? |
|---|---|
| espacio = suma de los tres internos, para (1/6, 1/6, 1/3) | **No.** −1/8 frente a −1/24: la suma es un tercio |
| espacio = suma de los tres internos, en alguno de los nueve giros | **No.** Haría falta que los tres ángulos sumen ½ |
| espacio = menos la suma de los tres | Sí cuando los ángulos suman 1: (1,1,1)/3 y otros cuatro de los nueve |

El último es exacto, pero equivale a decir que la energía total de ese sector es cero. No distingue el espacio de otro plano.

**Gemelo a la izquierda.** El peso del leptón es 3/8, todo en B − L. El del quark es 1/24 + 1/3 = 3/8. La igualdad solo dice que los cuatro estados tienen la misma longitud. Ese 1/24 es una carga al cuadrado, (½)²/6. No es la energía de una vibración: **coincidencia de número**.

## 6. La consecuencia, cuerda por cuerda

| cuerda | giro | qué se ha mirado | resultado |
|---|---|---|---|
| M1 | sextos, tres planos | carga derecha guardada de sus 132 multipletes; 49 son nuestra materia, sus espejos y los Higgs | todos en el tres, quark y leptón igual |
| M56 | (1/6, 1/6, 1/3) | sectores guardados: Q, u y e en el sector 2 | todos en el tres, por la tabla de giros |
| M60 | tercio | Q sin girar; u y e en puntos fijos | todos en el tres, por la tabla de giros |
| 23 cuerdas de orden cuatro, con una supercarga | (¼, ¼, ½) | espectro rehecho | 1636 entradas en 3/2, todas con carga de una fuerza; 9388 de materia, todas en ½ |
| las mismas 23, sin supersimetría | igual, más h | espectro rehecho | 956 de materia en 3/2, **0 sin pareja opuesta**; 8092 en ½, 3152 sin pareja |

En M56 y M60 no he rehecho la carga derecha campo por campo. Los cinco tipos de dato no son cinco pruebas independientes: M56 y M60 aplican la misma tabla.

**Contraejemplo encontrado.** «En el uno solo hay parejas de fuerzas» es falso sin supersimetría. Entre los Q de los conjuntos con tres netos, 10 entradas ocupan ese sitio. La regla que sobrevive es más débil: no tienen mano.

**Demostración de la regla débil.** El giro deja fija la supercarga, y h solo le cambia el signo. Entonces la condición sobre la carga izquierda w es que v·w sea entero y que d·w sea entero o semientero. Si w la cumple, −w también, con la misma mano. Por tanto las cargas del sitio 3/2 vienen en parejas opuestas.

**Límite de la demostración.** Vale para sectores sin girar y un lado izquierdo con solo desplazamientos; en los sectores girados ese sitio no da estados sin masa (sección 3). Hace falta además que todas las operaciones actúen sobre ese estado con +1 o −1. Un giro sin supersimetría que lo multiplique por otra fase queda fuera. No he comprobado M27, 610 ni M50.

## 7. Impuesto, observado, deducido

- **Impuesto:** D = 4, los giros, h, el color y las tres familias.
- **Observado:** el electrón distingue izquierda y derecha; su carga es la opuesta a la del protón.
- **Deducido:** el leptón no es la pareja del «uno» derecho en la clase estudiada; el espacio pone la mano.
- **No deducido:** el número de colores. Que haya tres planos internos no obliga a tres colores: las mismas cuerdas de orden cuatro llevan también factores SU(2), SU(4), SU(5) y SO(8).
- 4 está seleccionado, no explicado: este informe parte de D = 4.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14020 | Three SU(4) in SO(8) contain the SU(3) of the inner planes; the one whose 4 splits into signs 3 + 1 has the space sign as commuting direction, so space is not the fourth member of that 4 | symbolic |
| R14021 | The inner charge of the right 4 is 3/2 and -1/2 (three times), equal to -3/2 times B - L of lepton and quark: the counterpart of the lepton is the surviving supercharge | symbolic |
| R14022 | In the nine cyclic turns with one supercharge every massless right fermion of positive hand in a turned sector has inner charge -1/2; 3/2 occurs only in the unturned sector | symbolic, complete list |
| R14023 | In M1 all 132 stored multiplets have the inner charge of the triple entry, quarks and leptons alike | numerical |
| R14024 | In 23 order-four strings with one supercharge the 3/2 entry carries only charges of forces (1636) and all 9388 matter fields sit at 1/2 | numerical, tolerance 1e-6 |
| R14025 | Without supersymmetry matter does enter the 3/2 entry (956 fields in the same 23 strings, 10 Q entries among them): partner of a force is not a property of that entry | numerical, counterexample |
| R14026 | With left shifts only, if every operation acts on the surviving-supercharge entry by a sign, its left charges come in opposite pairs of the same hand: no handed matter there; 0 unpaired of 956 | symbolic, checked in 23 strings |
| R14027 | Under the bosonic map the sign of the space plane becomes the product of the five signs of SO(10), the hand of the family, neither lepton direction nor weak force | symbolic; only for strings that contain the copy |
| R14028 | The right energy of the space plane never equals the sum of the three inner ones in the nine turns; it is minus that sum when the angles add to one, which restates zero total energy | symbolic, complete list |

R14029 a R14039 quedan libres. **Mapa:** M1, M56 y M60 sin cambio.

## 9. Comprobaciones y siguiente paso

- Ejecutado: el programa completo, unos 20 segundos, y `ruff` del archivo. Sin pytest ni Lean.
- Exacto: secciones 3, 4 y 5. Con decimales y tolerancia 1e-6: las cuerdas de orden cuatro.
- La parte general de la sección 6 con supersimetría es conocida. Aquí no se cita una referencia nueva porque no la he abierto.

**Decisión.** No seguir buscando el cuarto color en los cuatro planos. **Siguiente paso:** usar R14026 como filtro barato en cualquier construcción nueva sin supersimetría: un campo del «uno» derecho nunca puede contarse como familia.
