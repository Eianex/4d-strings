**Qué se ha construido:** la cuerda 19:5, la primera sin supercompañeras en la que no sobran familias escalares de color, con su contenido completo, sus masas a nivel árbol y 31 573 reglas de carga examinadas. **No es D21:** sus fuerzas fallan por 3,3 o más.
**Qué predicción cambia:** D20 no está sola en la estructura, pero sí en la función. De 444 cuerdas con tres familias, 8 contenidos tienen candado, fuerza de la derecha y medias cargas ciegas. En cuatro de ellos, D20 y 9:0 incluidas, sobran siempre tres familias escalares; en los otros cuatro no sobran, y falta quien rompa bien la fuerza de la derecha. *La vía viva es 9:0, hermana de D20.*
**Qué es nuevo y qué es comprobación:** nuevo, el selector; la regla de *una sola carga de rotura*, que mata 19:5; y que los escalares del sector de la división reciben masa a nivel árbol de los campos neutros, con signo variable. Comprobación: el término D entre escalares corrientes, exacto en 11 772 parejas.

# build-sister: una segunda cuerda sin supercompañeras, elegida por lo que le falta a D20

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18350 a R18369, solo propuestas. Un autor, sin lector. La sección A se subió antes de contar candidatas (460f765f); lo que tenía mal está en la sección 1.

## Para el propietario

**Paso 1. La pregunta.** D20 es una cuerda de cuatro dimensiones sin supercompañeras y con tres familias. Tiene un defecto: le sobran tres familias de escalares con color. ¿Hay otra cuerda con lo bueno y sin eso?

**Paso 2. Qué hace especial a D20.** Un solo corte, que vale 1 o −1, hace dos cosas a la vez. Parte nuestra fuerza unida y parte la fuerza oculta. Como las dos se parten igual, las medias cargas quedan encerradas. *Ese es el criterio de búsqueda.*

**Paso 3. La cuenta.** Voy quitando:

| Condición | Cuerdas |
|---|---:|
| tres familias, sin taquión ni gravitino | 444 |
| con candado | 164 |
| y con fuerza de la derecha | 68 |
| y con medias cargas ciegas a la fuerza débil | 16 (8 contenidos) |
| y sin familias escalares de sobra | 8 (4 contenidos) |
| y con un escalar que rompa la fuerza de la derecha | 4 (2 contenidos) |
| y con al menos seis quarks nuevos para las fuerzas | 2 (un contenido: **19:5**) |

**Paso 4. Qué tiene 19:5.** Tres familias. Un quark pesado por cada Higgs. Ninguna familia escalar de sobra. Energía del vacío −0,012 M_s⁴, la mitad que D20. Trece quarks nuevos de tipo down, de los que una regla de tres valores deja ligeros justo tres.

**Paso 5. Parecía cerrar.** Con tres quarks nuevos a 2 · 10⁸ GeV, las fuerzas se juntan con fallo 0,39. *Pero esa cuenta dejaba la masa de los quarks libre.* Había que buscar de dónde sale.

**Paso 6. Por qué no cierra.** Una partícula protegida por una carga solo pesa si algo rompe esa carga. En D20 rompen dos campos distintos. En 19:5 los dos que rompen son *gemelos*, con exactamente las mismas cargas. Su producto, uno por el conjugado del otro, no lleva carga ninguna y no desbloquea nada. Entonces pasa una de dos cosas:

1. los quarks nuevos no pesan nunca; o
2. se quedan con la pareja de nuestros quarks down, y el down, el strange y el bottom pierden su masa.

**Paso 7. El resultado.** En las 31 573 reglas de orden dos y tres, siempre que todo pesa bien, no queda *nada* a energías intermedias. Sin nada ahí, el fallo es 3,3. **Una sola condición la mata: una sola carga de rotura.**

**Paso 8. Lo que gana D20.** Las medias cargas escalares de D20 son dobletes de la fuerza débil. Si su masa al cuadrado fuera negativa, romperían la fuerza débil a la energía de la cuerda. Nadie lo había mirado, porque nacen en el sector de la división. He calculado su choque con los campos encendidos: *en los puntos de D20 y de 9:0 puede ser positiva*. En el punto limpio de 9:0, por poco: depende de los tamaños exactos de los campos, que no he usado.

**Un aviso sobre mis signos.** A mitad del pase tenía el signo de ese choque al revés y saqué una conclusión bonita y falsa: que 19:5 protegía el color y rompía la fuerza de la derecha por sí sola. Un control lo descubrió. *Queda retirada.*

---

## 1. Correcciones a la sección A, abiertas

- **A2, "tres familias escalares quedan siempre solas": falso en general.** Supone que las tres familias salen sin girar por s. El sector de la división también puede traer familias. Lo exacto: entre los escalares corrientes, el número neto es 6 menos el neto de fermiones sin girar por s. En la lista sale 5, 4, 3, 2 o 0. Con V = (10,21,37) y (10,15,52) y ochos ciegos sale 3; en 1:9, 7:6, 19:5 y 19:6 sale 0. `symbolic` y `numerical`
- **A3, la tabla.** Faltaba la carga b de los que rompen: lo que no debe ser 0 es q(S6) + q(Fᶜ) + b. Con una sola b, ver la sección 4. `symbolic`
- **A3, la suma.** La corrige build-point20: los ochos entran en la cuenta.

## 2. El selector y la lista (`numerical`; orden `table`)

Listas limpias de build-nolock, los 20 contenidos. *No he hecho ninguna lista nueva.* Por cada cuerda, el mejor lugar de nuestras fuerzas.

Los 8 contenidos con ochos ciegos. F escalar: número neto de (4,2,1) corrientes. S6: fermiones (6,1,1).

| Cuerda | V | F escalar | S6 | rompe (4,1,2) | qué la para |
|---|---|---:|---:|---|---|
| 8:0 | (10,15,52) | 3 | 5 | sí | familias escalares; fuerzas 2,99 en build-nolock |
| 9:0 | (10,21,37) | 3 | 7 | sí | familias escalares; *viva en lo demás* |
| 10:0 = D20 | (10,21,37) | 3 | 7 | sí | familias escalares |
| 11:0 | (10,21,37) | 3 | 7 | sí | familias escalares |
| 1:9 | (4,21,92) | 0 | 5 | **ninguno** | nada rompe la fuerza de la derecha |
| 7:6 | (6,21,46) | 0 | 9 | **ninguno** | lo mismo |
| **19:5** | (18,23,31) | 0 | 13 | dos gemelos | sección 4 |
| 19:6 | (18,23,31) | 0 | 3 | dos gemelos | sección 4 |

- **Las hermanas con otra energía de vacío, 10:19 y 9:18 (+0,0083).** Tienen cuatro (1,2,1;8): medias cargas con fuerza débil. Cuando SU(8) se hace fuerte, romperían la fuerza débil. Caen en (d).
- **SU(5) y SO(10) volteadas: no examinadas.** La lista solo guarda cuerdas con color y fuerza débil en grupos distintos. Otras 2404 cuerdas sin taquión no tienen ese lugar y no se guardó cuáles son. Mirarlas exige repetir la búsqueda, y el encargo pedía no hacer listas nuevas.

## 3. La cuerda 19:5 (`numerical`)

Madre V = (18,23,31), fila (192,252,89,0), signos (0,0). Grupo SU(4) × SU(2) × SU(2) × SU(8) × SU(4)′ y siete U(1).

| Fermiones | sector | Escalares | sector |
|---|---|---|---|
| 5 (4̄,2,1) + 2 (4,2,1) | 0 | 62 neutros | 0 |
| 6 (4,1,2) + 3 (4̄,1,2) | 0 | 7 (1,2,2), 7 (6,1,1) | 0 |
| 13 (6,1,1), 3 (1,2,2) | 1 | 1 (1,1,1;28) y 2 (1,2,1;8) | 0 |
| 1 (1,1,1;28̄), 2 (1,1,2;8) | 1 | 64 neutros (con conjugados) | 1 |
| | | 2 (4,2,1), 2 (4,1,2) | 1 |

- Anomalía: solo una U(1), la que la cuerda cancela (10⁻¹³). Cinco choques Q u H de primer orden, uno por Higgs.
- Sin taquión y sin gravitino. Bosones menos fermiones: −96. Invariancia modular comprobada en la función de un lazo. **V = −0,012 M_s⁴** (I = 40,40 hasta τ₂ = 4, más −3,0 de cola).
- *Regla de los productos.* Dos fermiones del sector 1 toman los campos encendidos; dos del sector 0, los conjugados. Es la misma regla de una sola mano, contada desde cada mitad. `symbolic`
- Todo lo escalar que no tiene mano corriente viene por *parejas con las mismas cargas*. También los dos (4,1,2).

## 4. Por qué muere: una sola carga de rotura (`symbolic` y `numerical`; orden `below`)

*A mano, con orden tres.* Sea b la carga de los dos que rompen, s la de un S6 sin pareja y f la de Fᶜ.

1. S6 · S6 · B₁ · B₂* lleva 2s + b − b = 2s. No es 0. **S6 no pesa nunca por sí solo.**
2. Solo queda S6 · Fᶜ · B, con s + f + b = 0. Entonces el d ligero es el de S6.
3. Su masa es F · S6 · H · B*. Con F de carga −f da −f + s − b = 2s. Tampoco es 0. **El down no pesa nunca.**

*A cualquier orden, con la carga que queda después de romper* (q′ = q más un múltiplo de T₃ de la derecha):

| Orden de la regla | Reglas | Todo lo que sobra puede pesar | y las tres familias también | Contenido intermedio | Mejor fallo |
|---|---:|---:|---:|---|---:|
| 2 | 2048, todas | 1024 | 512 | ninguno | 3,28 |
| 3 | 29 525, todas | 10 814 | 1499 | ninguno | 3,28 |
| 5 | 60 000 al azar | 6995 | 152 | ninguno, un (1,2,2), o un (6,1,1) y un (1,2,2) | 1,49 |
| 6 | 60 000 al azar | 6120 | 477 | ninguno | 3,28 |

El fallo usa masas libres y M_R libre desde 10¹⁰ GeV: es el mejor caso. En 19:6 salen las mismas cifras en órdenes 2 y 3.

**Los 0,39 no valen.** Con el fallo de masas libres por delante quedaban 8 reglas de orden tres con 40 campos, D = 0, nuestras fuerzas justas, el color protegido y un (4,1,2) negativo. Dejan tres familias y tres S6, y piden M_R = 5 · 10¹³ GeV. A nivel árbol, las parejas de F y Fᶜ y diez de los trece S6 pesan con uno o dos campos. *Los otros tres tienen carga 2, las Fᶜ 2 y los que rompen 2:* es justo el caso de los puntos 2 y 3 de arriba. Las 48 reglas de orden dos con fallo 0,97 dejan parejas de F sin masa a ningún orden.

**Las otras dos condiciones, añadidas a mitad del pase.**

- *F = 0* (build-pot20). En los conjuntos de 40 campos hay 5 productos de tres con los tres encendidos, y 10 campos cuya F tiene un solo término. Ahí F no puede ser cero. Caen también por esto.
- *Pareja del ν^c* (build-nu20). Hay 70 fermiones neutros en el sector 1, el que casa con ν^c · N · (4,1,2). Con los 62 campos encendidos, los 70 pesan por su cuenta con tres campos o menos: sin regla no hay pareja libre. No he seguido, porque la cuerda ya cae.

## 5. Los escalares de la división reciben masa a nivel árbol (`numerical` con fórmula exacta; órdenes `sign`, `push`, `who`, `pairs`)

Choque de cuatro escalares, como en build-copy23, con los pesos exactos de E6. V = Σ c_ij |φ_i|² |φ_j|², en unidades de g².

- **Control:** entre escalares corrientes, c = +(p_i·p_j)/2 en las 11 772 parejas de neutros de D20 que lo permiten.
- **Entre uno corriente y uno de la división** el signo depende de la clase del corriente. Es + o − el término D, y con los campos sin girar de los planos 1 y 2, entre 1 y 3 veces. *No hay una mano oculta única:* es lo de las copias 23 y 1, no lo de la 13.
- **Consecuencia.** Con D = 0 entre los campos encendidos, los corrientes no reciben masa de D. *Los de la división sí, y de cualquiera de los dos signos.*
- No hay choques de tres escalares sin masa en 10:0, 9:0, 11:0 ni 19:5.

**Masa de los ochos escalares (1,2,1;8), que llevan fuerza débil.** El lazo de build-loop20 les da +0,088 g² M_s². La del árbol es c × Σ|φ|². Doy el valor mayor que puede tener la peor de ellas, eligiendo los tamaños con D = 0:

| Campos encendidos | c de la peor, en el mejor reparto |
|---|---:|
| 10:0, puntos de 42, 35 y 31 campos | +0,16 |
| 9:0, punto de 45 | +0,16 |
| 9:0, los 35 limpios de build-pot20 | +0,035 |
| 9:0, su dirección casi plana de seis campos | **−0,074** |
| cualquier dirección, el caso más negativo (media de cada pareja) | 10:0: −0,17; 9:0: −0,33 |
| 10:0, la pareja 492 y 493 que corre | 0 exacto |

*Cómo leerlo.* Con campos pequeños manda el lazo y no pasa nada. La dirección de seis campos solo rompe la fuerza débil si Σ|φ|² pasa de 0,088 ÷ 0,074 = 1,2 M_s², donde la fórmula ya no es fiable. Pero 35 campos de tamaño 0,3 a 0,6 suman de 3 a 13: *en los puntos donde cierran las fuerzas manda el árbol*. Ahí la condición cuenta, y en los 35 limpios de 9:0 el margen es estrecho.

**Para build-pot20:** los 128 escalares que quedaron fuera de su potencial no son neutros en esto. Cada punto y cada fondo debe añadir esta condición. Aquí doy el mejor reparto de tamaños, no el de su punto.

**En 19:5 y 19:6:** los dos signos son posibles. Con los 62 encendidos se puede proteger el color y dejar negativo un (4,1,2) (−0,02), y también lo contrario (−0,15 para el (4,2,1)). *La cuerda no elige.*

## 6. Límites

- Reglas: completas en órdenes 2 y 3; muestra en 5 y 6; sin mirar las demás. El argumento a mano es de orden tres.
- Los dos que rompen en 19:5 no tienen espejo: su término D no es cero. No hace falta para el resultado, pero encarece cualquier punto.
- Los números c de una pareja de gemelos son los de la diagonal; no he calculado el término cruzado. Una masa diagonal positiva es necesaria, no suficiente.
- La condición (b) está en sentido estricto: ninguna familia escalar de sobra. En D20 y 9:0 queda en manos del signo del lazo, que calcula build-pot20.
- Intentos contados: 1 contenido llevado hasta las fuerzas (19:5) y su gemelo 19:6. Ningún fallo menor que 1 sobrevive.

## 7. Títulos propuestos

- **R18350** (`symbolic`): selector. Candado y fuerza de la derecha piden que un mismo paso de orden dos pierda la raíz visible y la oculta.
- **R18351** (`numerical`): de 444 cuerdas limpias, 68 tienen candado y fuerza de la derecha; 16, en 8 contenidos, con medias cargas ciegas.
- **R18352** (`numerical`): 19:5, contenido completo, V = −0,012 M_s⁴, sin familias escalares netas.
- **R18353** (`symbolic` en orden tres; `numerical` en 2 y 3 completos): con una sola carga de rotura no hay pareja de color a energía intermedia con u, d, e masivos. 19:5 y 19:6 fallan por 3,28 o más.
- **R18354** (`numerical`): los escalares del sector de la división reciben de los neutros masa a nivel árbol con signo variable; en los puntos de 10:0 y 9:0 puede ser positiva; en la dirección de seis campos de 9:0 es negativa.

## 8. Siguiente paso exacto

En 9:0, con los 35 campos limpios de build-pot20 y *sus* tamaños, calcular la matriz 2 × 2 de masas de cada pareja de ochos, con el término cruzado. Si es positiva, sumar los ochos al potencial. Si es negativa, ese punto rompe la fuerza débil y cae.

Selector para quien busque otra cuerda: *dos campos que rompan con cargas distintas*, además de las condiciones de la sección A.

---

## A. A mano: qué tiene que traer la cuerda

Notación de build-point20. F = (4,2,1) lleva Q y L; Fᶜ = (4̄,1,2) lleva u, d, e y ν; H = (1,2,2) es el Higgs; S6 = (6,1,1) lleva una pareja de quarks tipo d. q es la carga de orden tres de la regla. V es el giro, W el paso de orden dos, s la división con (−1)^F.

### A1. (c) El selector: por qué D20 tiene candado y fuerza de la derecha, y (8,5,4) no

x es la raíz visible que une color y fuerza débil; y, la raíz oculta del candado. Hace falta V·(x+y), W·(x+y) y d·(x+y) enteros, con x e y perdidas las dos.

- En D20, V conserva las dos y **el mismo paso W pierde las dos**: W·x = W·y = 1/2, y d = 0. V deja entera una fuerza con parte derecha, y E7 oculta; W la corta a SU(4) × SU(2) × SU(2) y corta E7 a SU(8).
- En las madres E6 de (8,5,4), W conserva x y pierde y. Las pierden pasos distintos y la suma no cuadra.
- En las (9,1), V pierde x, y con ella la fuerza de la derecha.

**Selector en una línea: un solo paso de orden dos tiene que romper a la vez la fuerza unida visible y la E7 oculta, y el giro no puede tocar ninguna.** `symbolic`

### A2. (b) Tres familias escalares no se pueden evitar

Una familia de SO(10) es 16 = F + Fᶜ, y se diferencian en x. Como s pierde x, *F y Fᶜ de un mismo 16 tienen signo contrario bajo s*. De cada 16 sale entonces una de dos cosas:

1. F como fermión y Fᶜ como escalar;
2. F como escalar y Fᶜ como fermión.

Con seis familias y tres de cada fermión neto, quedan tres del tipo 1 y tres del tipo 2. Por tanto, entre los escalares sin girar por s,

    F escalares de una mano − F escalares de la otra = 6 − 3 = 3
    Fᶜ escalares: lo mismo, 3

**Tres (4,2,1) escalares quedan siempre solas.** D20 tiene 5 de una mano y 2 de la otra: 5 − 2 = 3. *No es un defecto de D20: es el precio de hacer los cuatro trabajos con un solo paso.* `symbolic`

Lo mismo trae un regalo: las tres Fᶜ escalares son las que rompen SU(4) × SU(2)_R. Por eso siempre hay fuerza de la derecha y campo que la rompe.

La condición (b) queda así: **exactamente 3 (4,2,1) escalares, o pocas parejas más, y que el lazo les dé signo positivo**. Ninguna simetría las hace pesar a nivel árbol. También se sigue algo para las familias: *Q y u de una misma familia nunca vienen del mismo 16*. Sus cargas q son independientes, y por eso el charm puede fallar.

### A3. (a) Las nueve masas

De build-point20: q(H) = 0; las tres F y las tres Fᶜ ligeras, opuestas dos a dos; suma de las tres igual a 0 módulo 3. Los S6 sin pareja son 0, 3, 6…, todos con la misma q distinta de 0.

- *Con las fuerzas.* La cuenta a mano de build-nolock pide de 5 a 8 fermiones S6 ligeros. El único múltiplo de tres es **seis**, que da un fallo de 0,1.
- *Para que el d ligero sea de Fᶜ*, S6 · Fᶜ · v tiene que estar prohibido: q(S6) + q(Fᶜ) distinta de 0 para las tres Fᶜ. Con q = (0,1,2) en las Fᶜ falla siempre. Luego las tres Fᶜ tienen **la misma carga**, y no es la opuesta a la de S6.
- *Contenido mínimo:* seis S6 fermiones o más, y un Higgs sin carga con choque de primer orden.

| q(F) | q(Fᶜ) | q(S6) | ¿S6 · Fᶜ · v prohibido? |
|---:|---:|---:|---|
| 0 | 0 | 1 o 2 | sí |
| 1 | 2 | 2 | sí |
| 1 | 2 | 1 | no |
| 2 | 1 | 1 | sí |
| 2 | 1 | 2 | no |

Los campos raros con color cuentan en la misma suma.

### A4. (d) y (e)

- *(d)* Todos los ochos ciegos al color y a la fuerza débil izquierda. Un 28 escalar neutro para nosotros, con mano visible: vale su D de siempre.
- *(e)* Sin taquión en ninguna puerta; cero gravitinos, contados en los sectores nuevos.

### A5. Orden de los filtros, y qué mata

1. (e) y tres familias.
2. (c) candado con fuerza de la derecha.
3. (d) ochos ciegos y 28 con mano.
4. Un quark pesado a primer orden.
5. (a) contenido: seis S6 fermiones o más.
6. (b) comprobar el 3 de A2.
7. (a) cargas: una regla de orden tres con todo lo de A3, D = 0, los que rompen con su espejo y ninguna U(1) de más.
8. Solo entonces, las fuerzas. Por azar, una de cada 24 baja de 1.
