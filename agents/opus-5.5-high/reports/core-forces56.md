**Decisión en 4D que cambia: M56 no recupera el puesto de cuerda viva, y M60 no puede tomarlo por las fuerzas. Con sus propias masas, M56 falla por 2,5 a 3,6 en los mejores casos encontrados y M60, en su punto Azc, por más de 6. Se admite 0,5.**

# core-forces56: ¿se juntan nuestras tres fuerzas con las masas propias de la cuerda?

> **Nota del 30 de diciembre de 2026, integración 86.** Los fallos de las fuerzas estaban inflados por ir a saltos en la intensidad común (R13925). M60 en Azc falla por 6,1 a 8,0, no por 6,3 a 8,2. Lo buscado en M56 (3,5) no se ha rehecho y es una cota superior.

> **Nota del 30 de diciembre de 2026, integración 78.** Registrado como R12580 a R12587; un autor. Dos de los productos de dobletes que se cuentan aquí valen cero (R12844, `core-zeros56`); el error no se ha rehecho sin ellos. **PRECISIÓN** (`core-thresh`): la corrección de la cuerda, que la sección 7 deja en «varias unidades», mueve las diferencias de M56 en 0,18 y 0,27 en el punto simétrico; en el de trabajo no se conoce.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12580 a R12590, solo propuestas. Rama `opus-5.5-high/core-forces56`. Un autor, sin revisar. Un lazo, nivel árbol, con supersimetría. Programa: [core_forces56.py](../scripts/core_forces56.py). Salida: [core_forces56.txt](../data/core_forces56.txt).

## 1. Primera página

**El problema.** Cada fuerza tiene una intensidad, que se escribe 1/α. Cambia con la energía. Cerca de la escala de la cuerda las tres deben salir de un mismo número. Las partículas de más cambian ese recorrido: cuanto más ligera es una, más lo cambia. `core-check70` vio que M56 falla por 4,3 en su punto. Aquí se pregunta si otro juego de valores lo arregla.

**La cuenta a mano, por pasos.**

- **Paso 1. Quitar lo que no sabemos.** No conocemos la intensidad de la cuerda. En la resta (5/3 de 1/α del color) − (1/α de la hipercarga) desaparece sola.
- **Paso 2. Pesar cada pareja.** En esa resta, cada factor diez que una pareja pesa por debajo de la escala de la cuerda suma o resta:

| Pareja de más | Puntos por cada factor diez |
|---|---|
| quark d | +1 |
| pareja de color con carga 1/2 | +3/2 |
| doblete de cargas 1/2 | 0 |
| suelta de carga 1/2 | −1/2 |
| doblete tipo Higgs | −1 |

- **Paso 3. Lo que piden las medidas.** Unos **+24** puntos; con el error admitido, unos +20. Casi no depende de m_S.
- **Paso 4. Lo que da M56 en su punto.** Color: 1,9 + 3/2 × 1,8 = +4,6. Higgs: −5,0. Las 25 sueltas: 31,5 / 2 = −15,7. Total: **−16**.
- **Paso 5. El error.** Faltan 40 puntos, y eso son 5,4 en 1/α. Con un margen de 3 hacia arriba y 10 hacia abajo por masa, baja a cerca de 4 con esos mismos tamaños.

**Qué clase de parejas lo arreglaría.** Parejas *con color* ligeras, con las sueltas y los Higgs pesados. Harían falta 20 factores de diez repartidos entre solo cuatro parejas de color (la de carga 1/2 cuenta vez y media). Una segunda resta, color menos fuerza débil, pide además unos dobletes de cargas 1/2 ligeros que compensen.

**Por qué M56 no lo hace.** Tiene 25 parejas sueltas que restan y 4 de color que suman. Todas sacan su masa de los mismos valores. Si se hacen pequeños para aligerar el color, las sueltas se aligeran también.

**Qué sale.**

| Caso, a m_S = 10⁸ GeV | Menor error encontrado |
|---|---|
| M56, 28 valores con sus masas, sin tocar nada | 5,5 |
| M56, los mismos 28 con otros tamaños | 3,5 |
| M56, el mejor de 37 juegos sorteados | 3,6 |
| M56, casi todos los campos encendidos, sin F = 0 | 2,5 |
| M60 en Azc | 8,2 (6,3 a 10¹² GeV) |

Un programa entero ha buscado además un juego de M56 con error menor que 0,5. No ha encontrado ninguno. A 10⁸ GeV lo descarta para todas las intensidades 1/α entre 8,5 y 31,5, salvo la franja de 22 a 23,5, que queda **sin decidir**. *Una búsqueda sin éxito no es una imposibilidad.*

**Qué añade a la ley 26 → 10 → 4.** Nada.

## 2. Impuesto, observado, deducido, primer fallo

| Impuesto | Observado que se usa | Deducido | Primer fallo |
|---|---|---|---|
| M56 y M60, tamaño de la cuerda, coeficientes 1 | Las tres intensidades en M_Z | La resta que no depende de 1/α de la cuerda, y el peso de cada pareja | Ninguno |
| Gauginos y higgsinos a 3 TeV; m_S elegido | | Hacen falta +24 puntos (+20 con error 0,5) | M56 da −16 en su punto |
| Margen: 3 hacia arriba, 10 hacia abajo | | Error 2,5 a 3,6 en M56; más de 6 en M60 | **Las tres fuerzas, en las dos** |

## 3. M56

### 3.1 La regla de las masas

Una masa se cuenta con el término más grande que dan los valores encendidos, con las reglas de ceros de `core-check70`, y se deja mover entre 10 veces menos y 3 veces más. En cada clase se usa la mejor asignación de parejas. En los Higgs se quita la pareja más ligera, que es la que se afina.

### 3.2 El juego de 28 valores, con otros tamaños (`numerical`)

He movido los tamaños pidiendo solo D = 0. **No** he pedido F = 0 ni que los seis dobletes sigan paralelos: es más fácil que el problema de verdad. El menor error, a m_S = 10⁸ GeV, es 3,5, con 1/α = 24, en 66 arranques. Es el mejor de muchos arranques, no un mínimo demostrado.

### 3.3 Otros juegos (`numerical`)

- **Los 50 campos a la vez**, con tamaños hasta 10⁻⁵, sin F: 3,1.
- **El valor 46.** Da masa, con un solo valor, a dos de las tres parejas de quarks d. Apagarlo parecía la salida: esas dos bajan a unos 10¹⁶ GeV. El error se queda en 2,5, porque las sueltas pierden también.
- **37 juegos sorteados** donde toda pareja de color y toda suelta tiene masa y D = 0 es posible: el mejor da 3,6, con 18 valores y el 46 apagado. Tampoco piden F.

Los de 2,5 y 3,1 cuentan masas de hasta 6 o 7 valores y dejan alguna pareja sin término puesta en m_S.

### 3.4 Búsqueda con un programa entero (`numerical`)

*Clase:* los 50 campos neutros pares, sin romper SO(8); valores X de 0,01 a 6; D = 0; ninguna ecuación F con un producto solo hasta cuatro campos; solo nuestras fuerzas sobre la materia; toda pareja de color y toda suelta con masa de hasta 8 valores; masas con suelo; error 0,5 o menos.

El programa es más generoso que la realidad: no conoce los dobletes paralelos, y una pareja sin término corto entra con el mayor tamaño posible. Por eso «ninguno» vale para toda la clase, y «sin decidir» no quiere decir que haya un juego.

| m_S (GeV) | Ninguno, para 1/α en | Sin decidir | Tiempo |
|---|---|---|---|
| 10⁷ | 12,5 a 18,5 y 25,5 a 28,5 | 18,5 a 25,5 (solo se probó hasta 21,5, 45 s) | hasta 150 s por ventana |
| 10⁸ | 8,5 a 22 y 23,5 a 31,5 | 22 a 23,5 | unos 7 minutos por cada media unidad |
| 10⁹ | 9,5 a 23,5 y 24,5 a 28,5 | 23,5 a 24,5 | unos 7 minutos por cada media unidad |

En las franjas sin decidir de 10⁸ GeV, la búsqueda local da 3,4 o más a 1/α = 23.

«Ninguno» quiere decir que el programa cerró el caso con coma flotante. No es una prueba formal. 
**Un falso positivo, que enseña algo.** Antes de exigir masa a todas las parejas salió un juego de 16 valores a 10⁷ GeV con error 0,5. Su pareja de color no tiene ningún término hasta 12 valores. El programa la ponía en m_S. Con sus masas de verdad el error pasa de 8.

## 4. M60 en Azc (`numerical`)

| m_S (GeV) | Masas propias | 3 arriba, 10 abajo | Libres hasta m_S |
|---|---|---|---|
| 10⁸ | 10,9 | 8,2 | 0,0 |
| 10⁹ | 10,4 | 7,8 | 0,0 |
| 10¹⁰ | 9,9 | 7,3 | 0,0 |
| 10¹¹ | 9,1 | 6,6 | 0,0 |
| 10¹² | 8,4 | 6,3 | 0,25 |

- **Quién falla.** No es el color: M60 sí tiene dos parejas de color ligeras, cerca de 10¹² y 10¹³ GeV. Son los nueve dobletes de cargas 1/2. Seis tienen masa solo con 12 a 16 valores, y tres dependen del campo E, que el protón limita. Todos empujan la fuerza débil.
- **No depende de las sueltas.** Con cualquier masa para las parejas sueltas, el error es el mismo.
- La masa se cuenta por cargas y por la regla exacta del lado derecho. No he quitado los términos que se anulan; quitarlos haría los dobletes aún más ligeros.
- Se dice de Azc, no de toda la M60.

## 5. Tabla final

| | M56 | M60 en Azc |
|---|---|---|
| m_S (GeV) | 10⁸ | 10¹¹ |
| Error con masas libres hasta m_S | 0,0 | 0,0 |
| Error con masas propias, punto guardado | 5,5 | 9,1 |
| Lo mismo con margen (3 arriba, 10 abajo) | cerca de 4; 3,5 moviendo los tamaños | 6,6 |
| Mejor caso encontrado | 2,5 (sin F = 0 y con masas de más en m_S) | no se han movido los tamaños |
| Números elegidos | m_S, 1/α, gauginos, un Higgs, 28 tamaños menos 13 condiciones | m_S, 1/α, gauginos, un Higgs, 33 direcciones, charm |
| Números reproducidos | ninguno | ninguno |

*Números elegidos:* una lista mínima. En los dos casos se eligen además la cuerda y qué campos se encienden. **Reproducido como predicción: nada, en ninguna de las dos.** Ni siquiera con tantos números libres salen las tres fuerzas.

## 6. Correcciones

1. `core-charm60`, R12272 y su tabla: «error 0 de 10⁹ a 10¹² GeV» deja caer cada masa hasta m_S. Con las masas de Azc el error es 6,3 a 7,8.
2. `core-m56`, R11804 y R11805: el mismo defecto. `core-check70` ya lo dijo del punto de 28 valores.
3. El siguiente paso de `core-check70` queda hecho, salvo las ventanas sin decidir.

## 7. Límites

- Un autor y un programa. Coeficientes de tamaño 1. Un lazo, sin umbrales de la cuerda. **Esos umbrales podrían mover 1/α en varias unidades y no se conocen en ningún punto de M56 ni de M60.** Un error de 3 no excluye la cuerda por sí solo: dice que sus masas no hacen el trabajo.
- Los gauginos a 3 TeV ayudan. Si pesan como m_S = 10⁸ GeV, hacen falta unos 12 puntos más.
- La búsqueda local no demuestra mínimos.
- No se ha mirado SO(8) roto, ni la paridad de orden cuatro, ni masas de color o sueltas de 9 valores o más fuera del punto conocido.
- M51 no se ha mirado.

## 8. Controles

- La cuenta a mano da 5,4 y el programa de `core-check70` da 5,5 para el mismo punto.
- El punto guardado, metido a mano en el programa entero, es admisible, con un error menor que el verdadero (0,95 a 1/α libre), como debe ser en una cuenta más generosa.
- M60 con masas libres vuelve a dar 0, como en `core-charm60`.
- `ruff` sin avisos. Ni pytest ni Lean.

## 9. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R12580 | 5/3 / alpha_colour - 1 / alpha_Y at k_Y = 5/3 does not contain the string coupling; per factor ten below the string scale a d pair adds 1, a half-charged triplet 3/2, a half-charged doublet 0, a half-charged singlet -1/2, a Higgs pair -1 | symbolic |
| R12581 | The measured couplings ask 22 to 25 such units (19 to 22 with a miss of 0.5) for m_S from 1e7 to 1e11 GeV with gauginos at 3 TeV; the 28-value point of M56 gives -16 | numerical |
| R12582 | With masses between a tenth and three times their value, no sizes found for the 28 values of M56 miss the forces by less than 3.5, with D = 0 only | numerical |
| R12583 | The value 46 gives two of the three extra d pairs of M56 their one-value mass; with it off the least miss found is 2.5 | numerical |
| R12584 | In 37 drawn sets of M56 where every coloured and single pair has a mass and D = 0 is possible, the least miss is 3.6 | numerical |
| R12585 | No set of the 50 even neutral fields of M56 with D = 0, no lone F term to four fields, only our forces, coloured and single pairs massive within eight values and own masses with floor misses by 0.5 or less for 1/alpha 8.5 to 22 and 23.5 to 31.5 at m_S 1e8 GeV, and 9.5 to 23.5 and 24.5 to 28.5 at 1e9; the gaps are open | numerical |
| R12586 | At point Azc of M60 the three forces miss by 6.3 to 8.2 with its own masses (3 above, 10 below) for m_S from 1e8 to 1e12 GeV, whatever the single pairs weigh; the miss of 0 in R12272 needs masses free down to m_S | numerical |
| R12587 | The miss of M60 at Azc comes from nine half-charged doublet pairs at 12 to 16 values, not from colour | numerical |

R12588 a R12599 quedan libres.

## 10. Siguiente paso exacto

Aplicar la regla a mano del apartado 1 a M51 antes de cualquier programa: contar cuántas parejas de color, sueltas y dobletes tiene y con cuántos valores pesan. Si las de color no son mayoría entre las ligeras, M51 falla por lo mismo. Si se quiere seguir con M56, lo que decide ya no es otro juego de valores, sino calcular los umbrales de la cuerda en su punto.

**Para el mapa**

- M56 — candidato, baja — con sus propias masas las tres fuerzas fallan por 2,5 o más en todo lo encontrado; faltan los umbrales de la cuerda.
- M60 — abierto, baja — en Azc las tres fuerzas fallan por más de 6; antes se dio por bueno con masas libres.
- M51 — abierto — sin esta prueba.
