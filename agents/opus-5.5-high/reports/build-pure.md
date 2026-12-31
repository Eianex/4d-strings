# build-pure · Una fuerza oculta sola, sin materia

**Qué se construye.** Cuerdas de tres familias completas con una fuerza oculta SO(10) sin ninguna materia y sin carga anómala: 27 cuerdas, todas con el giro de un sexto (1,1,2)/6.
**Qué cambia.** La escala de las supercompañeras deja de elegirse. La fijan dos números de la cuerda: la normalización de la hipercarga, k_Y, y el tamaño de la fuerza oculta. En estas 27 sale demasiado alta: 5·10¹⁰ GeV o más en las dos mejores y 10¹³ GeV o más en las de cargas enteras. *Ninguna es todavía la candidata.*
**Nuevo y conocido.** Nuevo: la regla de qué giros limpian la fuerza oculta, las 27 cuerdas y la escala mínima. Conocido: la anomalía universal, el freno y las listas de cuerdas de `sixth-susy`. **Elegido:** los giros, las redes y cuatro dimensiones, desde el principio. **Calculado:** cargas, familias, anomalía y escala.

Una sola autoría, sin lector, nivel árbol. Sin pytest ni Lean. Programa: `scripts/build_pure.py`. Salida: `data/build_pure.txt`.

## Para el propietario, por pasos

**Paso 1. Por qué una fuerza sola.** Una fuerza oculta que se hace fuerte da masa a las supercompañeras. Si tiene materia, esa masa depende de muchos valores que hay que elegir. Si no la tiene, solo depende de su tamaño y de su intensidad.

**Paso 2. Una ventaja gratis.** Si la fuerza oculta no tiene materia, la cuerda tampoco tiene carga anómala. La anomalía es la misma vista por todas las fuerzas; si una ve cero, todas ven cero. *Comprobado en las 27.*

**Paso 3. Cómo se limpia.** Un bloque grande, como E6, se rompe al girar. Cada trozo recibe una fase:

- Fase 0: es una fuerza.
- La fase de uno de los tres planos: es materia.
- Cualquier otra fase: *desaparece*.

Para romper sin dejar materia hacen falta fases de la tercera clase.

**Paso 4. Qué hace el 3 y qué hace el 2.** El giro de un sexto es un tercio y una media vuelta juntos.

- *Solo el tercio:* no sobra ninguna fase. El E6 oculto queda entero, con tamaño 12, y frena demasiado.
- *Solo la media vuelta:* no distingue materia de antimateria. No hay familias.
- *Los dos:* sobra la fase 1/2. El E6 se rompe a SO(10), de tamaño 8, sin materia. Y hay tres familias.

**Así que no es el 3 el que limpia: es el 2, y solo puede hacerlo porque el 3 está en el mismo giro.** Con dos tercios también se limpia, pero ahí nunca he visto las tres familias a la vez.

**Paso 5. La escala, como número.** Dos cuentas han de coincidir: la intensidad que llega desde lo que medimos y la que pide el freno. Se cruzan en un punto. La materia extra solo puede subir la escala, así que ese punto es un mínimo.

| k_Y | Tamaño 6 | Tamaño 8, SO(10) | Tamaño 12, E6 |
|---|---:|---:|---:|
| 5/3, la usual | 10⁷ GeV | 2·10⁹ | 9·10¹¹ |
| 2,04 | 5·10⁸ | **5·10¹⁰** | 10¹³ |
| 3,17 | 3·10¹¹ | **10¹³** | 6·10¹⁴ |

*El error es un factor 5 arriba o abajo.*

**Paso 6. Qué falla.** Las 27 tienen un k_Y grande. Las de cargas enteras, 3,17 o más: supercompañeras por encima de 10¹³ GeV, donde el Higgs de 125 GeV ya no encaja bien. Las dos de 2,04 bajan a 5·10¹⁰, pero no tienen top a primer orden y llevan más de doscientos estados con carga eléctrica fraccionaria.

**Paso 7. Qué se pide ahora.** El diseño *puede existir*. Le falta una fuerza oculta algo menor, de tamaño 5 o 6, o un k_Y cercano a 5/3.

---

# La cuenta

*Las secciones 1 a 4 se escribieron y se subieron antes de contar ninguna cuerda.*

## 1. Sin materia, no hay anomalía

La anomalía de un U(1) es la misma, salvo su nivel, vista por cada fuerza (`literature`: anomalía universal). Si una fuerza oculta sencilla no tiene ninguna materia, su parte es cero. Entonces lo es la de todas: **una fuerza oculta sin materia basta para que la cuerda no tenga carga anómala.** No hay que pedirlo aparte. Al revés no vale: sin carga anómala puede haber materia oculta con pareja.

## 2. Los estados sin girar: qué giros dejan una fuerza pura

Sea B un bloque sencillo de la red izquierda (E8, E6, D4…). Cada raíz α de B recibe una fase del desplazamiento, que es un carácter χ(α) del grupo de giros. Hay tres destinos:

- χ = 0: la raíz es un bosón de fuerza.
- χ igual a la fase de uno de los tres planos, o a su opuesta: la raíz es materia.
- cualquier otra χ: la raíz **desaparece**, ni fuerza ni materia.

*Enunciado* (`symbolic`). Sea H una fuerza sencilla que queda dentro de B. Las raíces de B que sienten H generan todo B. Si ninguna es materia, todos los caracteres que usa B están generados por caracteres que «desaparecen».

Consecuencias para giros con supersimetría N = 1:

| Giro | Caracteres que desaparecen | Qué puede romper B sin dejar materia |
|---|---|---|
| Un tercio, (1,1,1)/3 | ninguno | nada: B queda entero |
| Un sexto, (1,1,2)/6 | 1/2 | solo un corte de orden dos |
| Un sexto, (1,2,3)/6 | ninguno | nada |
| Dos medias vueltas | ninguno | nada |
| **Dos tercios, (1,1,1)/3 y (0,1,2)/3** | **los dos del segundo giro solo** | **un corte de orden tres** |

En la última fila hay nueve caracteres: 1 es fuerza, 6 son los tres planos y sus opuestos, y 2 sobran. Esos 2 son el segundo tercio.

*Comparación con y sin el 3.* Con el primer tercio solo, B no se puede romper sin crear materia. Al añadir el segundo, sí. Con dos medias vueltas no ocurre nunca: 1 + 6 opuestos ya llenan los cuatro caracteres (los opuestos coinciden y son 3). **Limpiar la fuerza oculta por giros es, en los estados sin girar, un efecto del segundo 3, o del 1/2 dentro del sexto (1,1,2).**

Una línea (una traslación, no un giro) da caracteres propios que tampoco coinciden con ningún plano. Rompe B sin dejar materia, sea de orden dos o tres.

## 3. Qué tamaño queda

Se busca k × C entre 5 y 8,4. Un corte de orden tres sobre un bloque deja (la mayor fuerza sencilla manda en el freno):

| Bloque | Cortes de orden tres | C de la mayor |
|---|---|---|
| E8 | E7, SO(14), SU(9), E6 × SU(3) | 18, 12, 9, 12 |
| E6 | SO(10), SU(6), SO(8), SU(5) × SU(2), SU(3)³ | 8, **6**, **6**, 5, 3 |
| D4, SO(8) | entero; SU(4), SU(3), SU(2)³ | **6**; 4, 3, 2 |
| A5, SU(6) | entero; SU(5), SU(4) × SU(2)… | **6**; 5, 4 |

Así que un solo 3 sobre E8 no basta (mínimo C = 9). Hacen falta **dos cortes de orden tres sobre E8**, por ejemplo E8 → E6 × SU(3) → SO(8), o uno sobre E6. Con un corte de orden dos, E8 deja E7 o SO(16): C = 18 o 14.

- *Una copia, k = 1:* SU(6) o SO(8). Posible desde E6 con un corte, o desde un bloque D4 o A5 sin cortar.
- *Dos copias, k = 2:* SU(3) sola. Posible desde E6 → SU(3)³ o un bloque A2.
- *Tres copias, k = 3:* SU(2). Un corte de orden tres sobre D4 deja SU(2)³.

## 4. Los estados girados (corregido después)

**Corrección mía.** Escribí normas de 4/3 y 14/9 para los estados girados. Eso vale si el giro actúa también a la izquierda. En estas cuerdas gira solo la derecha, y todo estado sin masa tiene norma izquierda 2, girado o no. El argumento sigue igual con ese número: un estado que siente SO(8) gasta al menos 1, uno que siente SU(6) al menos 5/6 y uno que siente SO(10) al menos 1. La materia oculta girada falta cuando el resto del desplazamiento no puede sumar justo lo que queda. Eso hay que contarlo.

**Predicción antes de contar** (`conjecture`): existe, con dos giros de un tercio, k = 1 y SO(8) o SU(6); y no existe con (1,1,1)/3 solo, salvo que el bloque oculto sea ya D4 o A5.

**Qué pasó con la predicción.** La fuerza pura existe, y sin anomalía, como decía. Con tres familias no la he encontrado en esa clase. Salió en la otra fila de la tabla: el giro de un sexto.


## 5. La tabla de fases, completa

`turns`, `symbolic` (cuenta exacta de caracteres). Giros con una supersimetría:

| Giro | Fases | Materia | Sobran | De qué orden |
|---|---:|---:|---:|---|
| (1,1,1)/3 | 3 | 2 | 0 | – |
| Dos medias vueltas | 4 | 3 | 0 | – |
| (1,2,3)/6 | 6 | 5 | 0 | – |
| **(1,1,2)/6** | 6 | 4 | **1** | 2 |
| **Dos tercios** | 9 | 6 | **2** | 3 |
| Un tercio y un sexto | 18 | 6 | 11 | 2, 3 y 6 |
| Dos sextos | 36 | 6 | 29 | 2, 3 y 6 |

## 6. Dos tercios de giro: pura o tres familias, no las dos

**Lista completa** (`numerical`): red E8 × E8 × E6, giros (1,1,1)/3 y (0,1,2)/3, nuestras fuerzas en el primer E8, color y fuerza débil separados con un sentido. 20 916 cuerdas, con repeticiones por simetría.

- La fuerza oculta sale del E6 en 1296 cuerdas en que el primer tercio no lo toca. De ellas, 45 tienen SU(6) pura y 24 SO(8) pura: tamaño 6, una copia. Es lo que pide el freno.
- El número neto de familias de esas 69 es 6, o desigual (12, 3, 3, 12, 3). *Nunca 3.*
- Hay 6588 con tres familias, y en **todas** el primer tercio actúa sobre los tres bloques.

**El choque** (`numerical`, lista completa). Fuerza pura: el primer tercio tiene que saltarse el bloque oculto. Tres familias: tiene que actuar en los tres. *El 3 que da las familias es el que mancha lo oculto.*

**Con una línea de orden tres** (`numerical`, muestra al azar, no lista). La línea separa un cuarto bloque, un E6 dentro del segundo E8. En la pasada mayor, 198 666 cuerdas:

| | Cuerdas |
|---|---:|
| SU(6) o SO(8) sin materia | 616 |
| Tres familias completas | 5385 |
| Las dos cosas | **0** |

Si no tuvieran relación se esperarían unas 17. Hay cuerdas repetidas y se cuenta solo la hipercarga usual, así que *es un indicio, no una prueba*.

## 7. El giro de un sexto: las dos cosas a la vez

Red N(E6⁴) menos un A2, giro (1,1,2)/6. La lista completa salvo simetría tiene 15 906 cuerdas con SU(3) × SU(2). En 1671 hay un bloque E6 que solo usa las fases 0 y 1/2 (`numerical`):

| Fuerza oculta pura | Cuerdas | Con tres familias |
|---|---:|---:|
| Una SO(10), C = 8 | 86 | **27** |
| Una o más SU(6), C = 6 | 10 | 0 |
| Las demás (E6, dos SO(10), SU(3)) | 22 | 0 |

*Por qué SU(6) no da nunca tres familias, no lo sé.*

**Controles.** La traza de las 22 cargas da cero en las 27 (error menor que 10⁻¹²). El recuento de materia coincide con otro programa del repositorio en las 18 cuerdas comparadas de la sección 6. Los netos sin línea coinciden en 60 de 60, salvo el nombre de la fase.

**Lo demás de esas 27** (`final`, `numerical`, solo cargas; k_Y hasta 3,7):

- *Direcciones planas.* En 73 de las 77 lecturas de hipercarga, D = 0 permite dejar exactamente nuestras fuerzas y SO(10), con rango 9. F = 0 no está mirado.
- *Cargas fraccionarias.* 53 lecturas las tienen todas enteras. En las otras, cada estado fraccionario tiene su pareja.
- *Un solo top a primer orden.* Seis lecturas; cuatro con cargas enteras.
- *Octetos y tripletes que quedan.* Ninguno, por la regla de la parte 465: hay una sola copia. Bajar las fuerzas débil y de color pide parejas Q y d.

## 8. La escala mínima

    1/α = [98,4 − 1,09 · ln(m/M_Z) − 1,75 · ln(M/m)] / k_Y,   M = 5·10¹⁷ GeV
    m = 1,1·10¹⁸ GeV · √y · exp(−2πy/C),   y = (1/α)/k

La primera es la subida de la hipercarga a un lazo, con partículas conocidas hasta m y supercompañeras después. La segunda es de `build-anombrake`. Toda materia extra con hipercarga baja 1/α, y eso sube m: **el cruce es un mínimo** (`numerical`, con el freno `heuristic`, factor 5).

El techo del Higgs, de unos 10¹⁰ a 10¹² GeV, es conocimiento general y no lo he recalculado (`heuristic`).

## 9. Las dos que más se acercan, y su primer fallo

| | (3, 22, 137, 4, 10) | (3, 22, 120, 9, 14) |
|---|---|---|
| Familias | tres completas | tres completas |
| Fuerza oculta | SO(10) pura | SO(10) pura |
| k_Y | 2,04 | 3,17 |
| Escala mínima | 5·10¹⁰ GeV (10¹⁰ a 2·10¹¹) | 10¹³ GeV (3·10¹² a 5·10¹³) |
| Cargas | 204 estados fraccionarios, con pareja | **todas enteras** |
| Parejas de más | 1 Q, 5 d | 0 Q, 16 d, 2 u |
| Top a primer orden | **ninguno: primer fallo** | uno solo |
| Primer fallo | sin top | **la escala, por k_Y** |
| Regla del protón | no mirada | no mirada |

## 10. Qué condición choca con cuál

- Fuerza pura y tres familias: *no chocan* con el giro de un sexto.
- Fuerza pura y tamaño 6: chocan, en esta red, con tres familias.
- Cargas enteras y k_Y pequeño: chocan en estas 27. Es lo que sube la escala.

**Propuesta única** (`conjecture`). Unir los dos giros que limpian: un tercio (0,1,2)/3 añadido al sexto (1,1,2)/6, sobre la misma red. Sobran 11 fases en lugar de una. El E6 oculto puede bajar entonces a SO(8), SU(6) o SU(5) sin materia. *Se sabe* que el sexto ya da tres familias con SO(10) pura; *no se sabe* si sobreviven al segundo tercio.

## Límites

- Las listas de cuerdas sin anomalía ya guardadas (5 de 768 en la clase de M1 y las 107 rígidas) no las he contado: solo guardan totales, no la materia de cada fuerza. De las 227 de una copia y las 215 de dos uso lo que dice `build-nextmother`, que encaja con la regla: SU(6) pura solo aparece con dos copias.
- De la fuerza oculta se cuenta solo un bloque E6. No he mirado las 776 cuerdas con un E6 intacto: su tamaño es 12.
- No se comprueba que las tres fuerzas se encuentren en ninguna de las 27. Sin F = 0, sin masas y sin origen de la constante que frena.
- k × C = 8 queda dentro del margen pedido, 5 a 8,4, solo en el borde.

## Títulos propuestos para el registro

- **R17980** (`symbolic`) A hidden simple force without matter forces the trace of every U(1) to vanish.
- **R17981** (`symbolic`) A block breaks without untwisted matter only through phases that are neither zero nor those of the three planes; the table of turns with one supersymmetry.
- **R17982** (`numerical`, complete list) E8 x E8 x E6 with two turns of order three: 69 strings with pure SU(6) or SO(8), none with three families; three families need the first turn in all three blocks.
- **R17983** (`numerical`, random sample) With an order-three line: 616 pure, 5385 with three families, none with both.
- **R17984** (`numerical`, complete list in its class) Turn (1,1,2)/6 on N(E6^4) minus A2: 27 strings with three complete families and a pure hidden SO(10), without anomaly.
- **R17985** (`numerical`, charges) In 73 of 77 readings D = 0 can leave only our forces and SO(10).
- **R17986** (`heuristic`, factor 5) k_Y and k C fix a least superpartner scale: 5e10 GeV for k_Y 2.04 and 1e13 GeV for 3.17 with SO(10).

R17987 a R17999 quedan libres.

## Siguiente paso exacto

Construir el generador doble, (1,1,2)/6 con (0,1,2)/3, sobre N(E6⁴) menos un A2, empezando por las 27 cuerdas. Para cada una, solo los segundos desplazamientos que cortan el SO(10) a SO(8) o SU(5) sin materia. Contar tres familias y k_Y. *Decide si la escala baja de 10¹⁰ GeV.*
