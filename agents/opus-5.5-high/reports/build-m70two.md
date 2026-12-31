**Qué se ha construido:** el vacío de M70 con la SU(6) oculta rota a SU(2), con F = 0 hasta cinco campos. Ahí la débil y el color se encuentran, y el freno y nuestras fuerzas piden el mismo 1/α, cerca de 12. *Con los productos de seis campos ese vacío no aguanta.* Y, sin depender de eso, *M70 se cierra*: en todos sus vacíos queda entera otra fuerza, una SU(3) "derecha" que mis cuentas no habían visto y que separa el hipercargado unas 28 unidades.
**Qué predicción o elección cambia:** (1) M70 no sustituye a M65, y sus tres D y su U(1) nueva no se predicen; (2) la condición "tres familias de E6 ligeras" no era gratis: las protege esa fuerza; (3) antes de medir fuerzas hay que mirar qué fuerzas enteras dejan los valores.
**Qué es nuevo y qué es comprobación:** nuevos aquí, el vacío con SU(2) oculta, el recuento de direcciones planas y la causa del cierre. Conocido: el grupo SU(3) × SU(3) × SU(3) dentro de E6, y que una U(1) extra puede romperse sola por sus acoplos a partículas exóticas ([Cvetič y Langacker](https://arxiv.org/abs/hep-ph/9511378), abierto el resumen). *Corrige a `build-trio` y a `build-sixthree`.*

# build-m70two: M70 con la fuerza oculta SU(2)

> **Nota (build-m65three, 31 de diciembre de 2026).** Los productos de seis campos de este programa son solo productos de dos cúbicos: falta la traza única. Que esos productos destruyan los vacíos de M70 queda *sin confirmar*. El cierre de M70 no depende de ello: se apoya en la SU(3) derecha que queda entera, que es una cuenta de cargas.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17641 a R17644 y R17700 a R17706, solo propuestas. Un autor, un programa, sin lector. Programa: [build_m70two.py](../scripts/build_m70two.py). Salida: [build_m70two.txt](../data/build_m70two.txt). Vacíos guardados: [build_m70two_points.json](../data/build_m70two_points.json).

**Elegido:** M70, su paridad y su top, la SU(2) oculta dentro de SU(6) y el tope de 0,8 para los valores. **Calculado:** el conjunto de campos encendidos, los vacíos, las masas y qué fuerzas quedan. **No calculado:** los coeficientes, sorteados entre 0,7 y 1,4 (dos sorteos). Las masas de los pares visibles usan el producto más corto de cada pareja. Las cuatro dimensiones y las seis compactas están puestas de antemano.

## 0. Una página

**Paso 1. La pregunta.** Una fuerza oculta frena el dilatón y fija la masa de los supercompañeros. Para eso pide un valor de 1/α, el inverso de la intensidad de nuestras fuerzas. Nuestras partículas dejan otro valor. ¿Coinciden?

**Paso 2. Lo escrito antes de mirar.** Una SU(2) oculta pide de 15 a 18. Tres familias de E6 dejan de 13 a 17. Las dos rectas se cortan en 16.

**Paso 3. El vacío.** Con la SU(2) oculta se encienden 127 campos a la vez. Hay vacíos con D = 0 y F = 0, las dos uniones y el top. Cuatro parejas de dobletes ocultos pesan poco, porque los dos tríos no se hablan. Eso rebaja lo que pide el freno.

**Paso 4. El número.** En el mejor de los 16 vacíos medidos, los supercompañeros salen entre 4 × 10⁶ y 10⁷ GeV y 1/α entre 11 y 12. Con eso la débil y el color se encuentran a una unidad. Hasta aquí, dentro del margen. Pero ese vacío solo cuenta los productos de hasta cinco campos. Con los de seis deja de serlo, y no he encontrado otro (sección C2).

**Paso 5. Lo que faltaba por mirar.** Al preguntar por la U(1) nueva conté qué bosones quedan sin masa. Esperaba dos raíces, las de la SU(2) oculta. Salieron ocho. Las otras seis forman *una SU(3) entera*, y cuatro de ellas llevan hipercarga: son bosones cargados, como los W, para la parte derecha.

**Paso 6. Por qué no se puede arreglar.** Solo S y los neutrinos derechos podrían romperla sin tocar nuestras fuerzas. Todos están en el triplete, ninguno en el antitriplete. Con cargas del mismo lado, D = 0 los obliga a valer cero. *Vale para todos los vacíos de M70, con cualquier paridad.*

**Paso 7. Lo que cuesta.** Esos bosones quedan ligeros hasta la escala de los supercompañeros. Cambian 1/α del hipercargado en 28,7 unidades. Mi margen era 1.

**Paso 8. La lección.** u, d y la pareja de D forman un triplete de esa SU(3). Por eso venían juntas las familias de E6. *Lo que protegía a las D era una fuerza, y esa fuerza es la que estropea el hipercargado.* Para romperla arriba hace falta al menos un espejo de la familia (S, neutrino, e).

## A. A mano, escrito antes de mirar ningún vacío (31 de diciembre de 2026)

**Lo que pide el freno.** La masa del gravitino cae como e^(−π·(1/α)/N) con una fuerza oculta SU(N) y dos copias a la vista. Al pasar de N = 3 a N = 2, el 1/α pedido baja a unos dos tercios. *(heuristic: exponente exacto, factor de delante puesto a 1)*

| Gravitino | SU(3) pide | **SU(2) pide** | con factor 3 o 1/3 |
|---|---|---|---|
| 10⁶ GeV | 26,3 | **18,0** | 18,7 y 17,3 |
| 10⁷ GeV | 24,1 | **16,6** | 17,3 y 15,9 |
| 10⁸ GeV | 22,0 | **15,2** | 15,9 y 14,5 |

El error que era ±2 para SU(3) es aquí ±1,3. Si la materia oculta pesa menos que la cuerda hay una rebaja: 0,1 quita 1,4 unidades y 0,01 quita 2,8.

**Lo que dejan tres familias de E6.** Tres D y dos parejas de Higgs de más a la escala de los supercompañeros, gauginos a 3 TeV, sin nada más. 1/α lo fija el hipercargado. *(numerical)*

| Supercompañeros | un lazo | **dos lazos** | lo que aún han de gastar débil y color |
|---|---|---|---|
| 10⁶ GeV | 13,5 | **13,1** | 5,9 y 3,0 |
| 10⁷ GeV | 15,2 | **15,0** | 5,6 y 3,1 |
| 10⁸ GeV | 17,0 | **16,7** | 5,5 y 3,4 |

**Las dos rectas se cortan** en gravitino ≈ 3 × 10⁷ GeV y **1/α ≈ 16**. No se ha ajustado nada entre medias. Las otras parejas gastan más y lo bajan.

**¿Es bastante fuerte?** Sí. La escala de la SU(2) sale a 5 × 10¹³–2 × 10¹⁴ GeV, un millón de veces el gravitino. Eso es entre 8 × 10⁻⁵ y 4 × 10⁻⁴ de la cuerda. *Todos los dobletes ocultos tienen que pesar más que eso.*

**Margen, dicho ahora:**

1. El 1/α del vacío y el pedido por el freno, con su propia rebaja y la misma masa para gravitino y supercompañeros, deben coincidir a **1,5 unidades**.
2. Las tres fuerzas deben encontrarse a **1 unidad** entre la mayor y la menor.
3. Ningún doblete oculto por debajo de la escala de la fuerza oculta.

## B. El vacío (R17641)

- **Elecciones: una.** Todas las raíces de SU(6) son equivalentes, así que solo hay una SU(2) de este tipo. La paridad y el top son los de M70. El conjunto de campos es el mayor que permite D = 0: 127 de 132.
- F = 0 hasta cinco campos: 120 ecuaciones, 388 términos. Con dos sorteos, 59 arranques dieron 56 vacíos. *(numerical)*
- Hay 36 dobletes ocultos. Los bosones pesados se comen 8. De las 14 parejas que quedan, **4 no tienen masa** con hasta tres valores en el caso general. Es lo esperado: dos SU(6) accidentales, y la segunda rotura deja 16 campos sueltos, que son 8 dobletes. Su masa llega con cuatro valores. *(numerical; la masa es una estimación por arriba)*
- Esas cuatro parejas pesan de 0,006 a 0,3 de la cuerda, unas 50 veces o más la escala de la fuerza oculta. El margen 3 se cumple.
- La rebaja del freno sale 10⁻⁴, y no 1. Por eso el 1/α pedido baja de 16 a 12.

## C. Débil, color y freno (R17642, R17643)

Gravitino y supercompañeros con la misma masa. El hipercargado de esta tabla *no* incluye los bosones de la SU(3) derecha.

| Vacío | Gauginos | Masa común | 1/α | falta en hipercarga, débil y color |
|---|---|---|---|---|
| "1 7", tal como salió | 1/20 | 4 × 10⁶ GeV | 11,9 | −0,4; −0,5; 0,5 |
| el mismo | 3 TeV | 1 × 10⁷ GeV | 11,4 | 0,5; −0,5; 0,5 |
| el mismo, otras masas | 1/20 | 5 × 10⁶ GeV | 11,9 | −0,5; −0,8; 0,8 |
| "0 3" | 1/20 | 9 × 10⁵ GeV | 12,4 | −1,4; 0,4; 1,4 |
| "1 7" movido | 1/20 | 6 × 10⁶ GeV | 11,8 | 0,0; 0,1; −0,1 |

**¿Sorteo o dirección plana? Dirección plana.** En "1 7" quedan 69 direcciones reales libres con D = F = 0, aparte de 15 giros de fase. Por la más empinada, 1/α de la débil cambia 14,7 por unidad de valor. La cuarta pareja de L más ligera cambia diez potencias de diez. Andando 0,18 por ellas las tres diferencias bajan de 1,0 a 0,2. *(numerical)*

*Conclusión honesta: que débil y color se junten es posible, no una predicción.* Sobran direcciones para elegirlo. Las fijarían los productos de seis campos y las masas de los supercompañeros. Ninguno de los dos está calculado.

## C2. Los productos de seis campos: el vacío no aguanta (R17705, R17706)

Aviso de `build-const`: cortar F en cinco campos no basta. Aquí es más grave que en M69.

- **Qué longitudes existen.** Todos los campos del conjunto tienen la misma carga módulo 3 en una combinación de las cargas de la cuerda. Por eso un producto permitido lleva siempre un número de campos *múltiplo de 3*. No hay ninguno de 4, 5, 7 ni 8. *(symbolic: sistema lineal módulo 3; el recuento directo da 128 productos de tres campos, ninguno de cuatro ni cinco, y 24 432 de seis)*
- **Tamaño del corte.** En el punto "1 7 movido", F falla por 1 al añadir los de seis. En M69 fallaba por 2 × 10⁻⁴. Los valores son grandes, de hasta 0,8, y el corte en cinco no era una aproximación.
- **Resolver de nuevo.** Con los de seis en forma de invariantes exactos, 6 arranques desde ese punto y 8 al azar no dan *ningún vacío*. El mejor queda en 10⁻⁷ y baja despacio, mientras 115 de los 127 campos caen por debajo de 0,05. Los campos se apagan, como vio `build-const`. *(numerical; no prueba que no exista un vacío)*
- **Lo primero que se omite** son los productos de nueve campos. Entre los 20 valores mayores del punto no hay ninguno. No he medido los demás.
- *Faltan* los invariantes de dos 6bar y cuatro 15 que no son producto de dos cúbicos.

**Consecuencia:** las tablas de la sección C valen solo para F cortada en cinco campos. No son un encuentro de fuerzas de M70. Tampoco lo eran los vacíos de `build-trio`, que tienen el mismo corte. El cierre de la sección D *no* usa ningún vacío.

## D. La fuerza que queda entera: el primer fallo (R17644, R17700, R17701)

**Cómo se ve.** Una fuerza se rompe si algún campo encendido lleva su carga. Se toman las raíces de la cuerda sin producto con ninguno de los 127 campos.

| | |
|---|---|
| Raíces sin romper | 8: 2 de la SU(2) oculta y 6 de una SU(3) |
| Hipercarga de esas 6 | 0, 0, +1, +1, −1, −1 |
| Campos que la sienten | 54, en 18 tripletes |
| De ellos, sin color, fuerza débil ni hipercarga | los 3 S y los 3 neutrinos derechos |

**Por qué D = 0 no deja romperla.** Los seis tienen solo dos pesos, (0,408; 0,707) y (0,408; −0,707). La primera componente es siempre positiva, y la suma con pesos positivos no puede dar cero. *(symbolic, dos líneas a mano; comprobado con todos los campos neutros y todas las paridades)*

**Lo que cuesta.** Los cuatro bosones cargados aportan −36/5 al ritmo del hipercargado, desde la escala donde se rompe la SU(3) hasta la cuerda.

| La SU(3) derecha se rompe a | falta de más en hipercarga |
|---|---|
| 10⁶ GeV | 31,4 |
| 10⁷ GeV | **28,7** |
| 10⁸ GeV | 26,1 |
| 10¹² GeV | 15,5 |

Para fallar por una unidad tendría que romperse por encima de 0,4 de la cuerda. *(numerical, un lazo)*

**La clase entera.** El mismo examen con los seis contenidos de `build-trio`:

| Contenido | Fuerza oculta posible | Fuerza derecha entera | Resultado |
|---|---|---|---|
| 0, el de M65 | SU(3) o SU(2) | ninguna | **sigue vivo** |
| 1, 2 y 5 | D = 0 no deja ni SU(3) ni SU(2) de la SU(6) | – | sin freno |
| 3, M70 | SU(3) o SU(2) | una SU(3) | cerrado |
| 4 | SU(3) o SU(2) | dos SU(3) | cerrado |

*Un desplazamiento puro de orden tres sobre M65 no mejora a M65.* Es completo para los 242 desplazamientos con esta SU(6). *(numerical)*

## E. S, las D y el protón: lo que se aprendió (R17702 a R17704)

El encargo pedía parar en el primer fallo. Estas cuentas ya estaban hechas y sirven para otra madre con la misma materia.

- **Quién enciende S.** Cada S da masa a dos D con un solo campo, y cada neutrino derecho une dos D con dos quarks d. Son acoplos de primer orden y con tres colores. Con escalares iguales en la cuerda, la masa² de S baja a entre −0,39 y −0,47, y la del neutrino a entre −0,34 y −0,49, en unidades de la masa inicial². Las D siguen positivas, a veces por poco (0,02). *(heuristic: un lazo, dos U(1) en vez de la SU(3) entera, acoplos de 0,7 a 1,4 veces los nuestros)* El mecanismo es conocido. Las masas de Z′ y D que imprime el programa *no valen*, porque la fuerza es una SU(3).
- **Qué productos vuelven con el neutrino.** L Hu, con cuatro valores o más, y D d, con uno. Rompen el número de leptones y la paridad.
- **El protón sigue a salvo a todo orden**, también con S y los neutrinos encendidos y con los 127 campos. Faltan QQQL, uude, udd, Dc u d y D Q Q. En esos productos el número de bariones sale solo de las cargas. *(numerical; cargas, sin efectos no perturbativos)*

## F. Correcciones a pasadas anteriores

- **`build-trio`:** las "dos U(1) de más" de M70 son en realidad parte de una SU(3) entera. El hipercargado de sus tablas omite 28 unidades. Débil y color no cambian. La idea de R17640, que una SU(2) oculta encaja con tres familias de E6, queda retirada para M70.
- **`build-sixthree`:** los ocho puntos guardados de M69 también dejan entera una fuerza que toca nuestras cargas: una SU(2) en cinco y una SU(3) en tres. Mi programa la descartaba sin avisar. M69 ya fallaba por las fuerzas; su desajuste publicado está mal.
- **M65 y M68:** bien. El programa de M65 exige que todos esos bosones pesen, y el punto de M68 no deja ninguna fuerza de más.

## G. Límites

- Se midieron las fuerzas en 16 de los 27 vacíos que cumplían las condiciones.
- La masa de las cuatro parejas tardías es una estimación por arriba, con el mayor producto y acoplo 1.
- El factor de delante del freno está puesto a 1. Mueve el 1/α pedido ±1,3.
- El cierre no depende de nada de eso: solo de las cargas de la cuerda y del ritmo del hipercargado.

## H. Entradas propuestas

| ID | Título | Estado |
|---|---|---|
| R17641 | Con F cortada en cinco campos, M70 tiene vacíos con SU(2) oculta y cuatro parejas de dobletes tardías | numerical |
| R17642 | En uno de esos vacíos cortados, débil, color y freno coinciden a una unidad en 1/α ≈ 12, con supercompañeros de 4 × 10⁶ a 10⁷ GeV | heuristic |
| R17643 | Ese encuentro se elige: quedan 69 direcciones planas | numerical |
| R17644 | En todo vacío de M70 queda entera una SU(3) derecha con bosones de hipercarga uno | symbolic |
| R17700 | Esa fuerza desplaza el hipercargado 28,7 unidades si se rompe a 10⁷ GeV: M70 se cierra | numerical |
| R17701 | Ningún desplazamiento puro de orden tres sobre M65 mejora a M65: de seis contenidos solo sobrevive el suyo | numerical |
| R17702 | Los acoplos a las D hacen negativa la masa² de S y del neutrino derecho | heuristic |
| R17703 | Con S y neutrinos encendidos, el protón sigue estable a todo orden por cargas; se rompe el número de leptones | numerical |
| R17704 | Corrección: los puntos de M69 dejan entera una SU(2) o una SU(3) que toca nuestras cargas | numerical |
| R17705 | En M70 los productos permitidos tienen 3, 6, 9… campos: ninguno de 4, 5, 7 ni 8 | symbolic |
| R17706 | Al añadir los de seis campos, los vacíos de M70 fallan F por 1 y en 14 arranques no aparece otro | numerical |

R17707 a R17709 y R17725 a R17734 quedan libres.

## I. Siguiente paso exacto

Un objeto: **M65 con la SU(6) oculta rota a SU(2)**, con el mismo programa. Su contenido enciende 141 de 141 campos con D = 0, no deja ninguna fuerza derecha y *ninguna* U(1) de más. F se resuelve desde el principio con los productos de hasta ocho campos. Primero, el margen por escrito: el freno pediría de 12 a 17 según la rebaja, y M65 con SU(3) daba de 21 a 24. Si sus parejas tardías no bajan 1/α hasta ahí, M65 se queda con su SU(3).

Y una regla para toda cuerda nueva, antes de medir fuerzas: *ver qué raíces dejan enteras los valores*. Tarda un segundo.
