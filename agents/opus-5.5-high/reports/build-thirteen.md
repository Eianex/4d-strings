# build-thirteen: la cuerda 13:3 con masas exactas

1. **Qué se ha construido.** Las 65 masas de un lazo de 13:3, exactas, y su bajada con todos los campos sueltos.
2. **Qué cambia.** *13:3 deja de ser candidata.* Lo primero que enciende es un campo con carga eléctrica uno: la compañera escalar de un electrón derecho. Rompe el electromagnetismo.
3. **Nuevo:** ese orden, cerrado con un programa exacto, y que ningún escalar de la división es negativo. **Comprobación:** la regla de signos contra 65 masas exactas.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18623 a R18629 y R18640 a R18649, solo propuestas. Un autor, sin lector. Datos: `data/build_thirteen.txt`. Código: `scripts/build_thirteen.py`. *Las condiciones A se subieron antes de integrar y no se han movido.*

## Para el propietario, por pasos

**Paso 1. Qué se pedía.** Una cuerda enciende primero sus campos de masa² más negativa. Queremos que sean neutros: así nuestras fuerzas siguen vivas. En 13:3 la regla aproximada decía «neutros», pero por muy poco.

**Paso 2. La buena noticia.** El escalar suelto que la regla ponía en cero es positivo: +0,007 (en g² M_s², como todo lo que sigue). Los 24 grupos sueltos lo son. Por ese lado 13:3 no se hunde.

**Paso 3. La mala.** Hay un campo sin color, sin fuerza débil y con carga eléctrica uno. La regla le daba −0,118. Su masa² exacta es **−0,168**, la más negativa de toda la cuerda; el neutro más negativo tiene −0,087.

**Paso 4. ¿Quién gana?** Un campo cargado solo paga energía eléctrica, y eso lo frena. Hay dos maneras de mirarlo, y pierde el neutro en las dos:

| | energía por campo | rompe |
|---|---:|---|
| campos pequeños: el cargado, solo | −0,168 | electricidad |
| campos pequeños: el mejor neutro, solo | −0,087 | nada nuestro |
| campos grandes: cargado + dos con color + neutro | **−0,037** | electricidad y color |
| campos grandes: neutros | −0,026 | nada nuestro |

En la bajada real, el cargado se enciende el primero y se queda encendido: 0,06, luego 0,12, luego 0,15 M_s².

**Paso 5. ¿Lo arreglarían los neutros, si fueran antes?** No. Por el camino de los neutros, la masa² del cargado no sube: pasa de −0,168 a −0,183.

**Paso 6. ¿Se para la bajada?** No hasta donde vale la cuenta. Con tope 0,05, 0,2 y 0,4 M_s², siempre llega al tope.

**Paso 7. Qué se aprende.** Mi búsqueda de «quién va primero» se cortaba a los 300 pasos y se le escapó justo este grupo. Con la regla de signos, el grupo ya daba −0,0296 contra −0,0304 de los neutros: un empate que no se veía. *He hecho la versión cerrada: tarda un segundo.* Hay que pasarla a las cuerdas que figuran como «primero, neutros».

**Paso 8. La decisión.** 13:3 sale. No propongo arreglo: haría falta otra cuerda, con ese campo cargado en positivo.

## 1. Las condiciones

| condición | resultado | ¿pasa? |
|---|---|---|
| 1. primero, neutros | neutros −0,0255; con carga y color −0,0371 | **no** |
| 2. sueltos positivos | el menor, +0,006 ± 0,0003 | sí |
| 3. se para cerca | no se para con Σφ² hasta 0,4 | **no** |
| 4. nada nuestro antes | la carga se enciende la primera | **no** |
| 5. queda SU(3) × SU(2) × U(1) y SU(8) | SU(8) sí; la hipercarga se rompe; SU(4) de color sigue entera por el camino neutro | **no** |

El margen en la 1 es 0,0116. El error, 0,0005.

## 2. Las masas exactas (`numerical`, un lazo)

| campo | exacta | malla fina | regla |
|---|---:|---:|---:|
| **eléctrico, 6Y = 6, sector 0** | **−0,1683** | −0,1687 | −0,1182 |
| neutro más negativo | −0,0863 | −0,0867 | −0,0844 |
| neutro del sector 2 | −0,0514 | −0,0518 | −0,0507 |
| neutro del sector 1 | −0,0471 | −0,0469 | −0,0422 |
| doblete débil más negativo | −0,0538 | – | −0,0422 |
| color más negativo | −0,0010 | – | −0,0084 |
| suelto que la regla ponía en cero, con fuerza débil | **+0,0077** | +0,0072 | 0,0000 |
| suelto más ligero, neutro | **+0,0063** | +0,0061 | +0,0084 |

- **La regla contra las 65:** diferencia media +0,005, dispersión 0,012, la mayor 0,050, justo en el campo que decide. Mismo signo en 54 de 65, contando los ceros como distintos.
- Una malla con cola 4 dio valores absurdos por redondeo; la descarté y usé cola 3.
- El doblete débil negativo es un Higgs posible. *Se encendería también él*, después.

## 3. Quién va primero (`numerical`, programa entero cerrado)

Partes u ≥ 0 de los 190 campos ordinarios, suma 1, todas las cargas cero, y nunca dos campos de un mismo producto de tres ni unidos por una fuerza.

| grupo | media |
|---|---:|
| **cualquiera** | **−0,0371** |
| solo neutros | −0,0255 |
| con un quinto de fuerza débil | −0,0251 |

- **El ganador**, a partes iguales: el cargado (6Y = 6, −0,168), dos tripletes de color de distintos sextetos de SU(4) (6Y = −2 y −4, +0,036 los dos) y un neutro (−0,051). Sus cargas suman cero.
- En el potencial entero de cuarto orden su energía es exactamente la de las masas: −0,0074 con Σφ² = 0,2. No tiene freno.
- Rompe la hipercarga y 9 de los 15 generadores de SU(4): del color queda SU(2). No toca la fuerza débil.
- El programa da el valor y la cota iguales. Con el «corte a 300», la búsqueda vieja daba −0,0272.

## 4. La bajada con todos los campos (`numerical`, árbol a cuarto orden y masas exactas)

| tope de Σφ² | energía ÷ g², neutros | todos | encendido, con todos |
|---:|---:|---:|---|
| 0,05 | −0,0034 | −0,0078 | cargado 0,061 |
| 0,2 | −0,0104 | −0,0192 | cargado 0,122; neutros 0,084 |
| 0,4 | −0,0173 | −0,0297 | cargado 0,151; neutros 0,254 |

- El tope es blando: el programa lo pasa un poco.
- **Por el camino neutro** se vuelven negativos, además, los dobletes débiles desde el principio, y el 28 de SU(8) con Σφ² entre 0,05 y 0,2.
- **Los escalares de la división no se encienden** en ningún caso. La x de bottom y tau sigue en cero, y SU(4) entera por el camino neutro.

## 5. Lo que no he recalculado

Fallan las condiciones 1, 3 y 4. Por eso no he seguido con la matriz de los up, las fuerzas con masas elegidas, las medias cargas (2;8) ni los neutrinos. Queda lo de build-noright: neutrinos 2500 veces demasiado ligeros, `heuristic`, y fallo de 3,5 en las fuerzas si x es única. *La parte de 4:1 la lleva build-coloursafe.*

## 6. Límites

- Un lazo en el punto sin campos. Árbol a cuarto orden para la bajada.
- La condición 1 usa F = 0 solo por productos de tres, sin cancelaciones entre dos productos. Más libertad solo podría bajar más a los cargados o a los neutros: no cambia que el grupo hallado existe.
- La bajada sale de dos arranques por caso. Da un punto más bajo, no el más bajo.
- El límite 0,42 usa el estado pesado de 73. No lo he recalculado en 13:3, porque no hace falta: falla antes.
- Un solo sitio para nuestras fuerzas.

**Elegido:** la cuerda y el sitio. **Reproducido:** nada nuevo medido.

## 7. Títulos propuestos

- **R18623** En 13:3 los 24 multipletes de la división tienen masa² positiva a un lazo; el menor, +0,006. `numerical`
- **R18624** En 13:3 el escalar más negativo es un singlete de carga uno, con −0,168. `numerical`
- **R18625** El grupo neutro de carga total con menor masa² de 13:3 contiene carga y color, −0,0371; los neutros solos, −0,0255. `numerical`, cerrado
- **R18626** La bajada propia de 13:3 rompe la hipercarga y no se para con Σφ² hasta 0,4 M_s². `numerical`
- **R18627** La regla de signos falla en 0,012 de media cuadrática y 0,050 como mucho en las 65 masas de 13:3. `numerical`

R18628, R18629 y R18640 a R18649 quedan libres.

## 8. Siguiente paso exacto

Pasar `build_thirteen.py close`, un segundo por cuerda, a las que figuran como «primero, neutros» o «no cae»: 9:20, 17:20, 4:1, 6:1 y 13:0, primero con la regla. Añadir una segunda pregunta que faltaba: *¿hay algún campo cargado o con color más negativo que el neutro más negativo?* Ese se enciende el primero aunque esté solo. Las que pasen las dos, con masas exactas solo en los campos que deciden.

## 9. Líneas para el mapa

- 13:3 · **descartada como vacío propio** · enciende primero un campo con carga eléctrica, −0,168 contra −0,087, y luego color
- La regla de los sueltos en 13:3 · se confirma · los 24 son positivos

## A. Condiciones, escritas antes de integrar

Masas en g² M_s², un lazo, en el punto sin campos. «Error» es la diferencia entre dos mallas de la integral en los campos que deciden.

1. **Primero, neutros.** Con todas las masas exactas, la media del mejor grupo neutro (carga total cero, D = F = 0) queda por debajo de la del mejor grupo con color o carga eléctrica, y por más que el error. Cuenta también un grupo que el programa encuentre ahora, no solo los dos de la regla (−0,0304 y −0,0288).
2. **Ningún suelto negativo.** La masa² exacta de los 24 grupos de la división es positiva, por más que el error. Cero dentro del error es «sin decidir», no «pasa».
3. **Se para, y se para cerca.** Con todos los campos libres, la bajada termina con Σφ² por debajo de 0,42 M_s² (1/α = 32; 0,27 con 20). Sale de (gx)² < 1/3 con x² = 2 Σφ². La masa² del estado pesado la tomo de 73: en 13:3 el más ligero que se cruza hay que mirarlo, y el número se recalcula con la misma fórmula.
4. **Nada nuestro se enciende antes.** Hasta donde se para, ningún campo con color o carga eléctrica tiene masa² negativa.
5. **Lo que queda:** SU(3) × SU(2) × U(1) y SU(8).

Si falla 1, 2 o 3, 13:3 no es la cuerda de trabajo. Un fallo no se cura eligiendo otros campos.

**Aviso escrito antes de empezar.** La regla da un campo solo con carga eléctrica a −0,118, el más negativo de todos. Su pareja de carga opuesta decide si entra en algún grupo. Y build-noright ya vio que los neutros corrientes dejan entera una SU(4) que contiene el color: *espero que 5 falle, salvo que se encienda un escalar de la división.*
