**Qué se ha construido:** cuerdas con *una sola* operación, de orden doce, que gira los tres planos ocultos ángulos distintos: (1, 7, 4)/12. Hay 115 limpias con tres familias en una red; 99 tienen candado. La mejor es la **73**.
**Qué cambia:** los planos ya no son gemelos, y top y charm ya no salen iguales. En la 73 solo el u del plano 3 tiene masa a primer orden. También cambia la cuerda de trabajo que propongo: 73 en vez de 12.
**Nuevo y comprobación:** nuevo, el giro de orden doce con una operación, las 115, y que con (1,2,3)/6 no hay familias posibles. Comprobación: el programa general repite el de orden seis estado por estado, y las anomalías.

# build-threeplanes: tres familias, tres planos, sin gemelos

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18511 a R18519 y R18560 a R18579, solo propuestas. Un autor, sin lector; nivel árbol. *La sección A se escribió y se subió antes de contar cuerdas (04a5bbf1) y no se ha tocado; sus correcciones están en el apartado 1.* Datos: `data/build_threeplanes.txt` y `data/build_twelve_strings.txt` (las 115, con su V). Código: `scripts/build_threeplanes.py` y `scripts/build_twelve.py`.

## Para el propietario

**Paso 1. El problema.** En la cuerda 12, cada familia era un plano oculto. Pero dos planos giraban lo mismo, 1/6 de vuelta. Como nada los distinguía, el top y el charm pesaban igual.

**Paso 2. Primer intento: girar 1/6, 2/6 y 3/6.** No sirve. Al repetir el giro dos o tres veces, un plano se queda quieto. Con un plano quieto, cada partícula zurda tiene su copia diestra, y las familias se cancelan.

**Paso 3. Segundo intento: añadir media vuelta que separe los gemelos.** Tampoco. La red oculta de estas cuerdas solo admite 72 giros compatibles, y ninguno es ese.

**Paso 4. Lo que la red sí admite.** Entre los 72 hay cuartos de vuelta. Un tercio de vuelta en cada plano y un cuarto que solo mueve dos dan un giro de orden 12 = 4 × 3:

- plano 1: 1/12 de vuelta;
- plano 2: 7/12;
- plano 3: 4/12.

Los tres ángulos son distintos, y sigue siendo *una sola operación*.

**Paso 5. Qué hace cada parte del 12.**

- **El 4** quita las supercompañeras y separa el color de la fuerza débil. Las dos cosas a la vez, con el mismo elemento.
- **El 3** mueve los tres planos y da las familias. No toca ni el signo ni el corte entre fuerzas.

**Paso 6. La ley de cargas sigue.** Hay doce cajones. La carga más un tercio del color es entera en los pares y semientera en los impares. Se cumple en los 149 256 estados de las 115 cuerdas.

**Paso 7. ¿Un top?** En la 73, sí a primer orden. Los tres u vienen uno de cada plano, y los tres e también. Solo el u del plano 3 entra en un producto con el Higgs. Los de los planos 1 y 2 quedan ligeros, sea cual sea el Higgs que se encienda. *La familia pesada es la del plano que gira un tercio.*

**Paso 8. Lo que la 73 tiene y no tiene.**

- *Tiene* una fuerza SU(8) entera como candado, sin fuerza de la derecha.
- *Sus medias cargas* no sienten ni el color ni la fuerza débil. Los escalares que trae quitar las supercompañeras, tampoco.
- *Sus tres fuerzas se pueden juntar*, con 1 ÷ α = 32. Elijo dos masas de parejas: es «cabe», no «sale».
- *No tiene* los tres Q en tres planos: vienen de los planos 1 y 2 y de otros cajones.
- *Le sobran* parejas de quarks y leptones, y la fuerza débil está dentro de una SU(3). Hay que romperla.

**Paso 9. Qué decisión permite tomar.** Pasar el trabajo de la 12 a la 73. Falta ver si no se cae y qué campo rompe esa SU(3).

## 1. Correcciones a la sección A

- **A9** esperaba cuatro productos en el cajón 0, con los cuatro dieces A, B, C y D. No he encontrado ninguna cuerda limpia con los cuatro. En la 73 salen dos de ellos, Q₁u₃ y Q₂u₃, cada uno con su Higgs, como decía A9. Los otros cuatro vienen de otros cajones.
- **«Las tres familias son los tres planos»** es cierto en la 73 para u y e. *Para Q no:* en ninguna de las 115 es cierto para los tres.

## 2. De qué está hecho el 12 (`symbolic`)

| potencia | giro de los planos | signo | V · x | qué hace |
|---|---|---|---|---|
| t⁴ | 1/3, 1/3, 1/3 | no | entero | familias; quiral |
| t⁶ | 1/2, 1/2, 0 | no | entero | conserva la supersimetría |
| t³ | 1/4, 3/4, 0 | **sí** | **semientero** | quita las supercompañeras y separa color y débil |
| t² | 1/6, 1/6, 2/6 | no | entero | la cuerda madre, con SU(5) y seis dieces |

Módulo vueltas enteras. t sale de t³ y t⁴: 4 − 3 = 1. *El signo y la lectura del color están los dos en el 4, y son el mismo elemento.* Por eso toda media carga vive en un cajón con signo.

## 3. El recuento (`numerical`; `build_twelve.py squares, twelve, exam, best`)

**Red E8 × E8 × E6.** Primero, los 3117 giros de orden seis con supercompañeras: 455 sitios SU(5) tienen seis dieces netos. Encima, todas las raíces cuadradas V, una por recuento de fases de las raíces.

| Paso | quedan |
|---|---:|
| V | 394 248 |
| cierran | 197 447 |
| sitio para color y débil, k_Y = 5/3 | 66 823 |
| tres familias iguales | 22 529 |
| y con candado | 3431 |
| **tres familias, sin taquión ni gravitino** | **115** |
| y con candado | **99** |

- Q + u = 6 en los 173 020 sitios mirados: la ley de A7.
- **¿Por azar?** Una de cada tres V con sitio da tres familias: la madre ya trae seis dieces. Lo raro es librarse del taquión: una de cada 196. Entre las que tienen candado pasa una de cada 35. *El candado ayuda.* No sé aún por qué.
- Las 115 tienen 186 sitios para nuestras fuerzas. Con candado y sin fuerza de la derecha, 35. De ellos, 11 dan un solo quark pesado por Higgs, y 8 no tienen tampoco SU(4): son las cuerdas 73 y 112.
- *Ninguna deja de salida solo SU(3) × SU(2).* En 65 sitios lo deja la condición D = 0.
- Las anomalías de 73 y 112 son cero, salvo el axión. `numerical`

**Segunda red, N(E6⁴) menos una SU(3)** (`draw`, un sorteo corto). 2620 V al azar con sitio: 913 con tres familias, 4 limpias, las 4 con candado. Dos de ellas tienen un sitio sin fuerza de la derecha, *sin ningún top a primer orden*. La red queda abierta.

## 4. La cuerda 73 (`build_twelve.py one 73:0`)

- **Fuerzas.** Nuestro lado: SU(3) de color, SU(3) que contiene la débil, SU(2) y fuerzas U(1). Oculto: SU(8) × SU(2)⁴. 464 fermiones zurdos y 676 escalares reales.
- **Familias.** Tres netas de Q, u, d, L y e. Parejas de más: 3 Q, 1 u, 10 d, 7 L y 1 e.

| | dónde nace |
|---|---|
| u | planos 1, 2 y 3; más una pareja en el cajón 6 |
| e | planos 1, 2 y 3; más una pareja en el cajón 6 |
| Q | planos 1 y 2, uno en el cajón 6, tres en el 8; menos tres en el 6 |
| d y L | cajones 0, 6 y 8 |

- **Masas de los u.** Productos de primer orden: Q₁u₃, Q₂u₃, Q₍₆₎u₃ y tres Q₍₈₎u₍₆₎. Cada uno, con su Higgs. u₁ y u₂ no están en ninguno. Si la pareja u del cajón 6 es pesada, la matriz tiene *una sola columna*: un quark pesado, aunque se enciendan varios Higgs. `symbolic`, con la lista `numerical`. *Suposición:* esa pareja es pesada.
- **Bottom y tau.** También tienen productos de primer orden: 13 para d y 6 para e. El e del plano 3 no está en ninguno; los de los planos 1 y 2, sí. *El orden de masas de bottom y tau no sale solo:* depende de qué Higgs baje.
- **Medias cargas.** 32, todas con SU(8) y una SU(2) oculta. No sienten color ni fuerza débil.
- **Escalares impares.** 64 reales, en los cajones 3 y 9. Sienten lo mismo que las medias cargas, y nada más.
- **D = 0** admite neutros encendidos que dejan solo SU(3) × SU(2), la hipercarga y SU(8). No he mirado F = 0.

| | 10:19 | 12 | **73** |
|---|---|---|---|
| operaciones | 3 | 1 | **1** |
| tres planos distintos | no | no | **sí** |
| quarks pesados a primer orden, por Higgs | 1, con 11 Higgs | 2 iguales | **1, con 6 Higgs** |
| fuerza de la derecha | sí | no | **no** |
| candado | SU(8) | tres fuerzas juntas | **SU(8)** |
| medias cargas que sienten la débil | sí | no | **no** |
| escalares impares con color o débil | sí | no | **no** |
| fallo de las fuerzas; 1 ÷ α | 0,0; 20 | 6,1; — | **0,0; 32** |
| fuerza débil de salida | SU(2) | SU(2) | dentro de SU(3) |

**Lo que le falta a la 12.** Parejas de Q. Con una, el fallo baja de 6,1 a 1,9. Con dos baja a 0: bastan 1,4 parejas de Q y 1,6 de d, contadas como parejas a 1 TeV. La 73 trae tres de Q, y por eso cuadra. `numerical`, un lazo

**La 112** se parece: mismo candado, medias cargas igual de ciegas. Sus tres u nacen todos en el plano 3, como triplete de otra SU(3). Sus fuerzas fallan en 1,9: solo trae una pareja de Q.

## 5. Límites

- Una red recorrida y otra solo sorteada. Colores y débil en un bloque, a nivel uno.
- Reduzco V por recuentos de fases: puede haber V distintas que tomo por iguales.
- Se eligen cuatro dimensiones, seis coordenadas compactas, el giro y V · x = 1/2.
- La fuerza débil de la 73 es parte de una SU(3). No he mostrado qué campo la rompe, ni que lo haga solo.
- Caída, masas de un lazo y triplete de color: son de build-onetest, build-boxmass y build-dtsplit.
- *Los 19 desplazamientos.* Sigo en 3117, contados otra vez de otra manera. Los 3136 de build-noexo quedan sin explicar; no afectan a lo de aquí si mi lista es la completa.

## 6. Títulos propuestos

- **R18511** Con k = 2 y un generador de orden seis, Q + u + e = 0: no hay familias, con ningún ángulo. `symbolic`
- **R18512** Con k = 1, el cajón 0 de un bloque E6 o E8 nunca da familias iguales. `numerical`, lista cerrada
- **R18513** El giro (7,2,3)/6 con un generador no da familias, con color y débil en un bloque a nivel uno. `symbolic` para k = 2 y 3; `numerical` para k = 1
- **R18514** 72 giros de la red E6 derecha conmutan con (1,1,2)/6; ninguno es una media vuelta que separe los planos 1 y 2. `numerical`, lista cerrada
- **R18515** El giro (1,7,4)/12 con una vuelta de más es un solo generador con tres planos distintos; su cuadrado es la cuerda madre. `symbolic`
- **R18516** En t, el signo y la separación de color y débil están en el factor 4; las familias, en el 3. `symbolic`
- **R18517** E8 × E8 × E6 tiene 115 cuerdas limpias de tres familias con este generador, 99 con candado. `numerical`, acotado
- **R18518** Cuerda 73: un solo quark up pesado a primer orden, el del plano 3, si la pareja u del cajón 6 es pesada. `numerical` y `symbolic`
- **R18519** Cuerda 73: medias cargas y escalares impares ciegos al color y a la débil, candado SU(8), fuerzas con fallo 0,0. `numerical`
- **R18560** A la cuerda 12 le faltan dos parejas de Q para juntar las fuerzas. `numerical`, un lazo

## 7. Siguiente paso exacto

En la 73, buscar el neutro que rompe la SU(3) de la fuerza débil a SU(2) y ver si *el mismo* da masa a las parejas de más: 3 Q, 1 u y 1 e. Hay 38 candidatos que sienten esa fuerza o la SU(2) de al lado. Lista cerrada: D = 0 y F = 0, con SU(8) entera. Decide si la 73 deja justo nuestro contenido o si le sobran quarks.

## A. A mano, antes de contar

**A1. (7,2,3)/6, tres ángulos distintos: k = 3.** La condición de V es la misma lista: la vuelta de más sube el cuadrado en 48/36 y 6 × 4/3 = 8 es par. h² = (1,2,0)/3 deja quieto el plano 3. Las partículas normales viven en los cajones 0, 2 y 4, que son la cuerda de h². Con un plano quieto, cada zurdo tiene su diestro: N = 0, y Q + u = 0. **Cerrado.** `symbolic`

**A2. k = 2.** Las partículas normales viven en los cajones 0 y 3, o sea, en la cuerda de h³. Para (7,1,2)/6 y para (7,2,3)/6, h³ es media vuelta en dos planos y deja quieto el otro.

1. Con un plano quieto, cada diez zurdo de fase φ bajo h viene con un diez diestro de fase φ + θ, donde θ es la vuelta del plano quieto: 1/3 o 2/3. Las fases de un diez que h³ deja pasar son tres: φ, φ + 1/3 y φ + 2/3.
2. Q, u y e de un mismo diez difieren en V · x = 1/3. Cada uno toma una de las tres fases.
3. Sea cⱼ el número de dieces con fase j/3. Los netos de Q, u y e son c₀ − c₁, c₁ − c₂ y c₂ − c₀. Suman cero.

*Q + u + e = 0: tres familias iguales son imposibles con k = 2, con cualquier ángulo.* **Cerrado.** `symbolic`; en el cajón 0, comprobado en todos los V de un bloque E6 o E8

**A3. k = 1.** Solo el cajón 0. En todos los V de orden seis de un bloque E6 o E8, Q, u, d, L y e nunca salen iguales. **Cerrado** para un bloque a nivel uno. `numerical`, lista cerrada (`build_threeplanes.py box0`)

**A4. El producto de primer orden.** En el cajón 0 pide un campo de cada plano: Q del i, u del j, Higgs del k. Une familias *distintas*. Si Q₁ u₂ y Q₂ u₁ usan el mismo Higgs, salen dos quarks iguales, aunque los ángulos sean distintos. Para que haya uno solo, Q₁ y Q₂ deben llevar *cargas distintas*; entonces sus Higgs son distintos. Dos planos con ángulos distintos lo consiguen solos: un mismo p no puede cumplir p · V = φ₁ y p · V = φ₂.

**A5. ¿Media vuelta que separe los gemelos?** No existe en esta red. La red derecha es E6. He mirado los 51 840 giros de su grupo; 72 conmutan con h. Ninguno es (0,1,1)/2 ni (1,0,1)/2. `numerical`, lista cerrada (`centre`)

Los que tratan distinto los planos 1 y 2 son de tercio de vuelta, y esos rompen también la supersimetría de h², o de *cuarto de vuelta*: (1/4, 3/4, 0). Este la conserva.

**A6. La salida: la raíz cuadrada de h.** Un cuarto de vuelta (1/4, 3/4, 0) por un tercio de vuelta en los tres planos da

    t = (1, 7, 4)/12 : tres ángulos distintos.

Es el giro de orden doce de la red E6, el de Coxeter. t² = (1,1,2)/6 salvo vueltas enteras: *el giro de siempre, con supercompañeras*. Otra vez una sola operación, t, con una vuelta entera de más que quita las supercompañeras. Mi enunciado de los planos gemelos pedía orden seis. Con orden doce no vale.

**A7. Ley de cargas.** V · x = 1/2, y cajones a = 0…11. Q + color/3 = a/2 (mod 1). Las normales están en los cajones pares, que son la cuerda de t², quiral. Q + u = N de t², y hacen falta N = 6. Condición de V: 12 V en la red y 6 V² entero.

**A8. El cajón 0 con tres condiciones.** Un fermión zurdo del plano i pide p · V = θᵢ + 1/2: 7/12, 1/12 y 10/12. Sea q la fase del Q de un diez; su u y su e tienen q + 1/2. Hay cuatro clases de dieces útiles:

| diez | q | da |
|---|---|---|
| A | 7/12 | Q en el plano 1; u, e en el 2 |
| B | 1/12 | Q en el plano 2; u, e en el 1 |
| C | 10/12 | Q en el plano 3 |
| D | 4/12 | u, e en el plano 3 |

Los cuatro a la vez dan un Q, un u y un e por plano, y con *cargas distintas*.

**A9. ¿Un top o dos?** Un producto une dos dieces distintos y planos distintos. Quedan cuatro: Q₁u₃H₂ (A, D), Q₂u₃H₁ (B, D), Q₃u₂H₁ (C, A) y Q₃u₁H₂ (C, B). Cada uno lleva *su propio Higgs*: **un solo quark pesado por Higgs.** Q₁u₂ no está: los dos son del diez A. *Espero:* si el Higgs ligero es uno, un top; las otras dos familias, sin masa a primer orden. `symbolic`

**A10. Qué la mata.** (a) E6 solo tiene tres dieces: los cuatro a la vez piden un bloque E8; (b) taquión en los cajones 1, 5, 7 u 11; (c) que N de t² nunca sea 6 con el candado.
