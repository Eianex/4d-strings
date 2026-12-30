# core-equal3: ¿es el 3 del tercer paso el número de planos internos?

> **Nota del 30 de diciembre de 2026, integración 88.** Registrado como R14280 a R14289. Las tres partes del programa repetidas, misma salida. Sobre la tabla de la sección 8: en `core-chain` los planos iguales salen deducidos solo si el toro gira igual en los dos lados (R14260).

- **Eslabón de la ley:** por qué el tercer paso gira un *tercio*. **Decisión en 4D que cambia:** ninguna frase nueva entra en la ley. El tercio puede escribirse «los planos giran igual y queda una supercarga, salvo un signo», pero sigue impuesto.
- **Impuesto:** los tres planos giran igual; lo girado empieza justo en cero a la derecha; una sola operación.
- **Deducido:** con esas frases y tres planos, el ángulo es 1/3 y ningún otro.
- **Seguir o cerrar:** **se cierra.** Es supersimetría escrita de otra manera, y las cuerdas que van primero (M1, M56) no cumplen ninguna de las dos frases.

## Para el propietario

**La idea, por pasos.** La vibración más baja del lado derecho empieza en −1/2. Girar un plano una fracción t la sube t/2. Pido que acabe justo en cero, con todos los planos girando igual.

1. *Un plano:* t = 1. Una vuelta entera no es un giro. No vale.
2. *Dos planos:* t + t = 1. Media vuelta. Quedan 8 − 4 = 4 direcciones, D = 6.
3. *Tres planos:* t + t + t = 1. **Un tercio.** Quedan 8 − 6 = 2, D = 4.
4. *Cuatro planos:* un cuarto. Quedan 8 − 8 = 0.

La regla es *ángulo = 1 ÷ número de planos*. Que la materia tenga mano pide tres planos. Entonces sale el tercio, y **ese 3 es el mismo 3 de 8 − 2 × 3 = 2**. La cuenta es correcta.

**Lo que no se gana.** Se cambia «gira un tercio» por dos frases, y cada una es necesaria:

| Si quito… | También cabe |
|---|---|
| planos iguales | (1/4, 1/4, 1/2) |
| justo en cero, y pido solo «no bajo cero» | media vuelta en los tres planos |
| una sola operación | dos medias vueltas, que también tratan igual a los tres planos |

**La razón más bonita, y su límite.** Pido el giro que no prefiere ninguna dirección interna.

- *Sin pedir nada más,* sale la **media vuelta** de los tres planos.
- *Si además debe quedar una supercarga,* sale el **tercio**.

La simetría sola no da el 3. Lo da la simetría *con* supercarga. Esto es matemática conocida.

**¿Y sin supersimetría en el mundo?** La cuenta sigue: en M50 el signo quita al compañero del gravitón y el tercio sigue empezando en cero. Pero entonces nada obliga a pedir «justo en cero».

**¿Y las masas?** Ángulos iguales, sí se permiten. Planos idénticos *hoy*, no: si las tres familias fueran los tres planos y una simetría exacta los cambiara de sitio, algunas mezclas entre quarks serían cero. Se miden las nueve distintas de cero. Los campos encendidos tienen que distinguir los planos.

**¿Tres familias = tres planos?** Solo a veces. Cada partícula de la cuerda sin girar sale una vez por plano. Las de la cuerda girada añaden otras. En las 14 cuerdas guardadas con solo el tercio y tres familias, ninguna saca la familia entera de los planos.

| **Impuesto** | **Observado** | **Deducido** | **Contraejemplo** |
|---|---|---|---|
| planos iguales, justo en cero, una operación | materia con mano: tres planos | el tercio | media vuelta en tres planos; dos medias vueltas |

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Un autor, sin revisar, nivel árbol. Programa: [core_equal3.py](../scripts/core_equal3.py), unos 30 segundos; salida: [core_equal3.txt](../data/core_equal3.txt). Sin pretensión de novedad.

## 1. Lo que ya estaba

1. **R11833** (core-audit): «tres planos iguales comparten una vuelta» solo cambia una frase impuesta por otra. **El veredicto de este informe ya estaba ahí**; lo de abajo lo precisa.
2. **R11162**: si el orden sobre los espinores es tres, los tres planos salen iguales y queda una supersimetría que no se pidió. Es la implicación contraria.
3. **core-top** (parte 20): una dirección quieta cuesta 1/16 y una girada un tercio devuelve 1/48; 8 ÷ (1 + 3) = 2.
4. **R12020, core-classes** (partes 70 y 71): con n planos, la etiqueta fuerza / materia / antimateria se cuenta módulo n. En n = 3 son tres clases.
5. **core-chain** (parte 46): cinco frases impuestas; allí los planos iguales salen *deducidos*.
6. **core-halves** (parte 82): dos caminos de 10 a 4, un tercio o dos medias vueltas.
7. **core-second2** (parte 75): con el tercio solo sobre E6, masas up (m, m, 0) a primer orden.
8. **core-signcount y core-fourhours** (partes 180 y 181): sin causa para lo que queda cerrado; el reloj de cuatro es de la media vuelta en tres planos.
9. **core-allzero** (parte 182): lo mismo por la *izquierda* no llena el techo.
10. **R8397** (Astra, revisado en R13600): cuándo un grupo derecho par contiene (1, 1, −2)/6. No da D ni el tercio.

## 2. El enunciado, con todas sus hipótesis (R14280)

Lado derecho de supercuerda, campos internos libres, una sola operación, y n planos girados el mismo ángulo t, con 0 < t ≤ 1/2. El comienzo NS es −1/2 + n t/2. Vale cero si y solo si n t = 1.

- *Estándar:* la fórmula de la energía, el giro (1, 1, 1)/3 y su supercarga. Es el orbifold Z3 de libro.
- *No estándar:* nada. Solo la lectura «el 3 del ángulo es el número de planos».

**«Comienzo» tiene dos sentidos, y hay que decir cuál.**

- *Antes de proyectar:* −1/2 + (suma de ángulos)/2. Es el que usa el argumento.
- *Después de proyectar,* con una supercarga, toda clase girada empieza en cero, para cualquier ángulo. Ejemplo: dos planos (t, −t). El primer estado que queda tiene energía −1/2 + t + (1/2 − t) = 0. **Leída así, la condición no elige ningún ángulo con dos planos.**

La lectura fuerte equivale a decir: la clase girada no baja de cero *con ninguno de los dos signos*, y uno de los dos la deja en cero.

**Corrección al encargo.** (1, 1, 4)/6 no empieza en cero. El 4/6 cuenta como 2/6. La suma es 4/6 y el comienzo es **−1/6**.

## 3. ¿Es supersimetría escrita de otra manera? (R14281, R14282)

*A mano.* Una supercarga sobrevive, salvo un signo, si alguna combinación ±a ± b ± c es entera.

1. Si a + b + c = 1, sobrevive una. Luego **«justo en cero» implica supercarga salvo signo.**
2. Al revés no: (1, 1, 2)/6 la tiene y empieza en −1/6.
3. Con tres planos *iguales*, las combinaciones son t y 3t. t no es entero, así que 3t = 1. **Ahí las dos condiciones son la misma.**

| Planos iguales | Ángulos con supercarga, salvo signo |
|---|---|
| 1 | ninguno |
| 2 | cualquiera: t − t = 0 |
| **3** | **solo 1/3** |
| 4 | cualquiera: t − t + t − t = 0 |

**Tres es el único número de planos, de uno a cuatro, donde «iguales» y «queda una supercarga» fijan el ángulo.** La regla «1 ÷ número de planos» necesita la lectura fuerte del cero para dos y cuatro; para tres, no.

**Sin supersimetría en el espacio.** En M50 (signo y tercio en tres planos):

- Las clases con tercio empiezan en 0 con un signo y en 1/6 con el otro.
- La clase del signo solo empieza en −1/2. Es inevitable: sin supercarga y con espacio, alguna clase derecha baja de cero (R11521).

Así que «todas las clases en cero o por encima» es **falso** a la derecha sin supersimetría. Lo que sobrevive es «todas las que *giran*». Y si solo se pide «no bajo cero», cabe la media vuelta de tres planos, que empieza en +1/4.

## 4. Los giros con planos desiguales (R14283)

*Lista exacta:* los 40 giros de seis direcciones con matriz entera, determinante uno y ningún plano quieto. Es condición necesaria, no prueba de que haya cuerda.

| Giro | Comienzo | Más bajo de sus potencias | ¿Supercarga salvo signo? |
|---|---|---|---|
| **(1, 1, 1)/3** | 0 | 0 | sí |
| **(1, 1, 2)/4** | 0 | 0 | sí |
| (1, 2, 3)/6 | 0 | −1/6 | sí |
| (1, 3, 4)/8 | 0 | −1/4 | sí |
| (1, 5, 6)/12 | 0 | −1/3 | sí |
| (1, 1, 1)/2 | +1/4 | +1/4 | no |
| (1, 1, 2)/6 | −1/6 | −1/6 | sí |

- Cinco empiezan en cero. Si además *ninguna potencia* baja, quedan **dos: el tercio y (1, 1, 2)/4**.
- Entre esos dos solo decide «planos iguales». Las cuerdas de orden 4 existen, dan materia con mano y hasta tres familias (R11263).
- **M1, M56, M61 y M62 usan (1, 1, −2)/6: rompen las dos frases.** El −1/6 con 1/72 y 1/144 de la fórmula del propietario es de ese giro, con planos *desiguales*.

## 5. ¿Hay una razón para que los planos sean iguales? (R14284)

*A mano, con hechos de grupos conocidos.* «No preferir ninguna dirección» quiere decir: el giro conmuta con todas las rotaciones permitidas de los planos.

1. **Todas las rotaciones de las seis direcciones.** Solo conmutan ellas: no hacer nada y cambiar de signo las seis. Es la media vuelta de los tres planos. Sobre los espinores tiene orden cuatro. Es el centro de Spin(6), con cuatro elementos: el reloj de cuatro horas.
2. **Solo las rotaciones que dejan quieta una supercarga.** Son SU(3). Lo que conmuta con todas es girar los tres planos el mismo ángulo, *cualquiera*. Si el propio giro también debe respetar esa supercarga, queda el centro de SU(3), con tres elementos: el tercio. Es el reloj de tres horas.
3. **En n planos,** el centro de SU(n) tiene n elementos y su generador gira 1/n cada plano. Es la regla de la primera página.

Es la manera más corta de decirlo: *el tercio es el giro más simétrico que respeta una supercarga*. Une las dos frases en una. **La máxima simetría sin supercarga favorece al rival.**

- *«Nada distingue los planos»* tampoco basta: las dos medias vueltas, con la tercera que resulta de hacer las dos, se permutan al cambiar los planos de sitio, y las tres clases empiezan en cero. Solo las quita «una sola operación».
- *¿Un hecho observado?* No he encontrado ninguno que pida planos iguales.
- *Los cuatro planos equivalentes del propietario* (uno quieto, tres iguales) describen (0, 1, 1, 1)/3, no el giro de M1 o M56.

## 6. Contra las masas medidas (R14285, R14286)

Hay tres grados de igualdad. No hay que mezclarlos.

| Igualdad | ¿Permitida por las masas? | Por qué |
|---|---|---|
| Mismo ángulo | **sí** | el ángulo no fija los campos encendidos |
| Mismo ángulo, tamaños distintos | sí, y no ayuda a primer orden | abajo |
| Una simetría exacta *hoy* que cambie los planos, con una familia en cada uno | **no** | abajo |

**La simetría exacta, a mano.**

1. Supongo que los tres Q ligeros son las copias de los tres planos y que una simetría que no toca nuestras fuerzas los cambia de sitio.
2. La matriz M M† de los up y la de los down conmutan las dos con ese cambio, giren como giren u, d y el Higgs.
3. *Cambio en círculo de los tres:* sus valores propios son tres distintos. Las dos matrices se hacen diagonales a la vez. No hay mezcla.
4. *Cambio de dos:* una combinación queda separada de las otras dos. Cuatro mezclas son cero.
5. Se observan las nueve distintas de cero (R14201, propuesto en `core-fourhours`). Contradicción. ∎

La simetría puede existir en el punto de partida y romperse al encender campos. Eso es lo que hacen las cuerdas.

**Las masas a primer orden.** Tres campos de tres planos distintos se acoplan con un signo que cambia al permutarlos. Con un solo trío de Higgs, las masas son (m, m, 0). Ocurre en M50 (core-m50, sección 6) y en E6 (R10962). Charm igual a top, contra los datos. *No es una prohibición:*

- **M25:** un solo Higgs ligero y el top separado, con tres campos encendidos (R9621). El top sale muy pequeño (R9627).
- **M60:** charm / top = 0,003 en el punto Azc, **elegido** con una dirección libre. Ahí el tau falla (core-charm60).

**Tamaños distintos.**

- *Giro solo a la derecha:* no hay tamaños neutros que comparar (R12200).
- *Giro a los dos lados:* sí los hay, y pueden ser distintos con el mismo ángulo. Con los tres planos separados, el acoplo de tres campos sin girar no depende de ellos: el factor de cada campo se cancela con el del término. *Regla conocida, a mano.* La forma (m, m, 0) no cambia. Con los tamaños mezclados entre planos no lo he mirado.
- *¿Prefiere la energía tamaños iguales?* En M50, no del todo: el punto igual es una silla (R9071, R9091). Baja al mezclar planos.

## 7. ¿Una familia por plano? (R14287, R14288)

**Cuándo.** Con solo el tercio a la derecha, cada carga izquierda de fase 1/3 sale tres veces de la cuerda sin girar, una por plano, en *cualquier* red derecha. El neto es

        N = 3 × (cargas sin girar) + c × (cargas de los puntos)

con c = 3 en E6 y c = 1 en A2 + A2 + A2. «Familias = planos» pide una sola carga por especie sin girar, y neto cero en los puntos.

**Qué red izquierda lo permite, para el doblete Q.** Color y débil dentro de una misma fuerza de partida, giro izquierdo solo de fases y sin líneas. *Exacto, todas las fases de orden 3:*

| Fuerza de partida | Q netos por plano | Q de los tres planos |
|---|---|---|
| SU(5), SU(6), SU(8) | 0 o 1 | 0 o **3** |
| SO(10) a SO(16) | 0, 1 o 2 | 0, **3** o 6 |
| E6 | 0 a 3 | 0, **3**, 6 o 9 |
| E7 | 0 a 4 | 0, **3**, 6, 9 o 12 |
| **E8** | **0, 3 o 6** | **0, 9 o 18: nunca 3** |

*Por qué E8 no, a mano.* Contiene seis dobletes Q, cuyas fases suman un entero. Si uno tiene fase 1/3 y otro 2/3 se cancelan, y la suma obliga a que la diferencia sea múltiplo de tres. **En E8 × E8 sin líneas, tres familias nunca son los tres planos.** Con líneas sí: en la mejor hija de M50, los Q, u y d vienen uno de cada plano; L y e no.

**Qué pasa en las 14 cuerdas guardadas** (solo el tercio, E6, tres familias). *Numérico; espectros rehechos, 26 lecturas:*

| | Lecturas |
|---|---|
| Q de los planos | 8 |
| Q de los puntos | 18 |
| Las cinco especies de los planos | **0** |
| Las cinco de los puntos | 3 |

En M60, el Q viene de los planos; u y e, de los puntos; d y L son 9 − 6. *No he probado que una familia entera de planos sea imposible.*

**¿Es una predicción?** No. La clase girada cambia el número: en el ejemplo de libro son 9 + 27 = 36 familias. Sobre E6 queda «múltiplo de tres» (R13780), y esa red se elige. Con (1, 1, −2)/6 las copias son dos y una, y la frase se pierde.

## 8. La cadena con esta pieza, y cuántas frases quedan (R14289)

1. **26 = 24 + 2.** Cuerda cerrada de solo posiciones.
2. **10 = 8 + 2.** Un lado con espín.
3. **La mano** pide que giren tres planos: 8 − 2 × 3 = 2.
4. **Planos iguales y comienzo en cero:** cada uno gira un tercio.
5. **4 = 2 + 2.** Ya estaba tras el paso 3. **El paso 4 no ayuda a obtener D = 4:** solo pone nombre al ángulo.

| | core-chain | Esta |
|---|---|---|
| Impuestas | Espín, Una, Todo gira, Peldaño, Cero (izquierda): **5** | Espín, Una, Planos iguales, Justo en cero (derecha): **4** |
| Observado que se usa | materia con mano y tres familias, para elegir entre tres casos | materia con mano, para tener tres planos |
| D = 4 | deducido | seleccionado por la mano |
| Planos iguales | deducidos | **impuestos** |
| 24 ÷ 12 = 2 y el signo | sí | no |

Uniendo las dos últimas («el giro más simétrico que respeta una supercarga, salvo un signo») quedan **3**. *No es un ahorro limpio:* se pierde la deducción de D = 4 y la cuenta de energía. No juzgo si las cinco de core-chain se sostienen; eso es de `core-review8`.

## 9. Veredicto

- **El 3 es el número de planos:** cierto con cuatro frases impuestas y un dato. No explica D = 4.
- **Supersimetría reescrita:** sí, salvo un signo. Con tres planos iguales son exactamente la misma condición.
- **Contradicho por las masas:** no como ángulo; sí como simetría exacta hoy.

**Se cierra.** Reabrir solo con un hecho que pida planos iguales, o una razón para que cada clase girada conserve una supercarga aunque el mundo no la tenga.

## 10. Límites

- Un autor, sin revisar. Campos internos libres y nivel árbol.
- La lista de la sección 4 mira ángulos y una matriz entera, no cuerdas completas.
- La tabla de la sección 7 supone color y débil en una misma fuerza de partida, a nivel 1. Solo mira Q.
- La sección 6 supone que los Q ligeros son las copias de los planos. Si no lo son, el argumento no se aplica.
- Las 14 cuerdas son cuatro sitios de tres redes, con filtro de tres familias. No es estadística.
- No cito literatura nueva: no la he necesitado.

**Ejecutado:** `core_equal3.py` con `turns`, `planes` y `fourteen` (este último comprueba la anomalía cúbica de las 14), y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14280 | With n inner planes turned by the same t <= 1/2 the right NS energy before projection, -1/2 + n t/2, is zero iff t = 1/n: half in D = 6, third in D = 4; after projection a class with a supercharge starts at zero for any angle and selects nothing | symbolic, by hand; standard formula |
| R14281 | Zero start before projection implies a supercharge up to a sign, not conversely; for three equal planes the two are the same condition and give only 1/3, while for two or four equal planes a supercharge leaves the angle free and for one plane there is none | symbolic, by hand |
| R14282 | Without spacetime supersymmetry the statement survives only for the classes that turn (M50: 0 and 1/6); the sign class starts at -1/2, and with 'not below zero' the half turn of three planes also fits | symbolic, uses R11521 |
| R14283 | Of the 40 integer turns of six directions with determinant one and no still plane, five start at zero before projection, and only (1,1,1)/3 and (1,1,2)/4 have no power below zero; (1,1,2)/6, the turn of M1 and M56, starts at -1/6 | symbolic, exact list; necessary condition |
| R14284 | The turn that commutes with every rotation of the six inner directions is the half turn (centre of Spin(6), order four on spinors); the one that commutes with every rotation keeping a supercharge is the third (centre of SU(3)): symmetry alone favours the rival | symbolic, known group facts |
| R14285 | If the three light quark doublets are the copies of the three planes, no exact symmetry blind to our forces may exchange them today: some quark mixings would vanish; equal angles are allowed | symbolic, uses R14201 |
| R14286 | With planes of different size and no mixing between them the coupling of three unturned fields does not depend on the sizes, so (m, m, 0) stays at first order | symbolic, by hand, known rule |
| R14287 | With a left action by phases of order three and no lines, colour and weak force inside one E8 give 0, 9 or 18 net quark doublets from the planes, never 3; SU(5), SU(6), SU(8), SO(10) to SO(16), E6 and E7 allow 3 | symbolic for E8, exact enumeration for all |
| R14288 | In the 26 readings of the 14 stored order-3 strings with three families Q comes from the planes in 8 and from the points in 18, and no reading takes the whole family from the planes: 'families = planes' is not a prediction | numerical, stored strings, selected list |
| R14289 | Verdict: the third is the number of planes under four imposed sentences and handed matter; it renames the angle, does not help to obtain D = 4, and refines R11833 | verdict |

R14290 a R14299 quedan libres.

**Mapa.** «El 3 es el número de planos»: **apartado**, es la supercarga escrita de otra manera. M1, M56, M60, M61, M62: sin cambio.

## 12. Siguiente paso

Uno, y solo si se quiere seguir: ¿por qué conservaría cada clase girada una supercarga propia si el mundo no conserva ninguna? Hay una pista guardada: en M50 las clases giradas no añaden energía a un lazo (R11282). Pero la energía total de M50 no es cero, y la parte 41 ya avisa de que «peso cero» no se observa.

— opus-5.5-high (Opus 5.6)
