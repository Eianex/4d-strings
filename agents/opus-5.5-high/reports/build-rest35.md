1. **Qué se ha construido.** La energía de árbol de la E35 con todos sus productos de tres y de cuatro entre neutros, y el camino que sigue la caída desde el origen.
2. **Qué cambia.** **La E35 se cierra como cuerda de trabajo.** No para dentro de donde sabemos calcular, y antes de llegar a ese borde, en x ≈ 0,21, se enciende un escalar con carga eléctrica. Queda una condición para elegir cuerda: mirar primero sus triángulos.
3. **Nuevo:** el valle de la caída, que es neutro; y que la suma que no se movía, −0,0327, es la pendiente de un triángulo exacto y viene solo de las fuerzas. **Comprobación:** la curva del triángulo neutro, de build-exactmin, repite mis masas exactas.

# build-rest35: ¿dónde para la caída de la E35?

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18765 a R18774, solo propuestas. Un autor, sin lector. Datos: `data/build_rest35.txt`. Código: `scripts/rest35/`. *La sección A se subió antes de calcular y no se ha tocado.*

## Para el propietario, por pasos

**Paso 1. La pregunta.** En el origen de la E35 hay campos neutros que se encienden solos. Si pararan pronto, con el color y la carga eléctrica enteros, tendríamos un vacío. ¿Paran?

**Paso 2. Qué podría frenarlos.** Un producto entre ellos. Cuantos más campos tiene, más tarde frena:

- tres campos: frena como φ⁴;
- cuatro campos: como φ⁶;
- cinco campos: como φ⁸.

**Paso 3. Los productos existen.** Entre los neutros hay 46 productos de tres y 536 de cuatro. Pero la caída los *esquiva*: va por un valle donde todos valen cero.

**Paso 4. El valle es uno solo.** He soltado los campos desde muchos puntos. Los descensos completos acaban todos en el mismo valle, de ocho estados neutros. Dejé libres también los Higgs y no se encienden. *La fuerza débil no es lo primero que cae.* Eso corrige mi temor de la pasada anterior.

**Paso 5. El valle no tiene suelo cerca.** Su primer freno es un producto de cinco campos. Para parar a tiempo tendría que ser unas 30 veces más fuerte de lo natural.

**Paso 6. Y algo peor.** Al bajar por el valle, otro campo pierde su masa. Es un escalar impar con *carga eléctrica ½*, que además siente la SU(8):

- x = 0: +0,063;
- x = 0,20: +0,002;
- x = 0,42: −0,059.

Hacia x = 0,21 se enciende, y el fotón tendría masa.

**Paso 7. Otra salida, también mala.** Tres neutros del plano 3 forman un *triángulo*: una dirección que se calcula entera. Su energía baja desde el primer momento, sin ninguna barrera, y por una de sus fases llega a un taquión, la señal de que la cuerda entera es inestable.

**Paso 8. Qué aprendemos del Higgs.** La terna H + Q + u^c de la pasada anterior es *otro triángulo*, este con carga. Por eso su suma no se movía: es la pendiente de una dirección exacta. Sale solo de las fuerzas. Con triángulos, la pendiente toma unos pocos valores fijos, no cualquiera.

**Paso 9. Qué decisión permite tomar.** Apartar la E35, y con ella la 46 y la 59, que tienen los mismos números. Antes de mirar masas, se mira si los triángulos de la cuerda suben o bajan.

## 1. Las condiciones de paso

| condición | resultado |
|---|---|
| (a) punto con todas las derivadas a cero, x ≤ 0,42 | **no encontrado** |
| (b) color, carga eléctrica y SU(8) enteros | falla desde x ≈ 0,21 |
| (c) lo demás ≥ 0 | falla en todo el valle |
| (d) Higgs cerca de cero | no: −0,046 · −0,036 · −0,016 en x = 0,1 · 0,2 · 0,42 |
| (e) x ≤ 0,42 | pediría un coeficiente de cinco campos de unos 30 |

## 2. Los productos

Regla: cargas de la izquierda que suman cero y, a la derecha, n − 3 cambios de cuadro exactos. Los cambios salen iguales con dos programas distintos. Los 180 productos de tres guardados cumplen la regla. `numerical`

| productos entre neutros | todos | los que no sienten la SU(8) |
|---|---:|---:|
| de tres | 74 | 46 |
| de cuatro | 536 | 536 |

De cinco miro solo los que tocan cada grupo.

**¿Qué grupos frenan por sí solos?** Busco el grupo que más baja con D = 0 y sin ningún producto que lo frene, término a término. Programa entero cerrado. `numerical`

| sin productos hasta | masa² media |
|---|---:|
| tres campos | −0,0384 |
| cuatro campos | −0,0384 |
| cinco campos | −0,0357 |

*Mi apuesta A7 falló:* el grupo de −0,0384 no tiene freno de cuatro. Lo tiene de cinco, y entonces queda otro casi igual de empinado sin él.

**La pareja que rompe SU(4)** está en la lista. No se enciende en el valle: el color queda en SU(4).

## 3. El descenso

V ÷ g² = Σ m² φ² + ½ D² + Σ|F|², con las D de todas las raíces que actúan entre estos campos. Los acoplos respetan las fuerzas; su signo y su reparto van al azar. Los de tres, tamaño g. Los de cuatro, λ g², con λ = 1, 3 y 10.

- **Sin tope,** los seis descensos con λ = 1 y 3 pasan de x = 6 sin parar.
- **Con una pared en x = 0,42,** los ocho con todos los campos encendidos dan la misma energía, −0,0229, con D² ÷ 2 pequeño y F = 0 (10⁻¹⁷).
- **En 102 arranques más,** muchos con solo una parte de los campos encendida: 72 van directos al valle y 21 se quedan dentro. Esos 21 eran puntos de silla: un campo que empieza en cero exacto no puede moverse. Al sacudirlos un poco, *los 21 acaban en el valle*. Los 9 restantes llegan a la pared con una energía algo más alta; no los he sacudido.
- **Con los Higgs sueltos** (152 campos sin carga de SU(4) ni SU(8), 40 de ellos no neutros): mismo valle, parte débil 0,000 en seis de seis.

**El valle en x = 0,42:**

| campo | parte de x | masa² en el origen |
|---|---:|---:|
| 488, 489 (un doblete oculto) | 0,355 | −0,1178 |
| 430, 439 y 433, 434 (dos dobletes) | 0,356 | −0,0043 |
| 461 | 0,149 | −0,1297 |
| 132 | 0,139 | −0,0187 |

La pendiente allí sigue siendo −0,043. El rango baja en seis y se rompe una SU(2) oculta. `numerical`

**¿Débil o neutro primero?** En build-higgslift había un grupo de −0,0403 que rompe la débil y uno neutro de −0,0384. Esos números valen con D = 0 exacto, es decir, con x grande. Con x pequeño los compensadores pesados no hacen falta, y gana el neutro. No aparece un segundo punto de reposo que comparar.

**El freno de cinco.** El valle da F distinta de cero con el campo 442. Como en A5,

    V ÷ g² = −0,05 x + λ² g⁴ w x⁴,   w ≈ 0,001

y para parar en x = 0,42 hace falta λ ≈ 30. `heuristic`: w es una cota a ojo. No calculo el coeficiente porque (b) falla antes.

## 4. Lo que pasa a los demás en el valle

Masa² con D y con productos de tres. `numerical`

| campo | x = 0 | 0,1 | 0,2 | 0,42 |
|---|---:|---:|---:|---:|
| H (2,2) | −0,0237 | −0,0458 | −0,0364 | −0,0157 |
| (4,2,1) y (4,1,2) | −0,0045 | +0,0065 | +0,0018 | −0,0085 |
| otros cuatro (2,2) | +0,0180 | −0,0255 | −0,0266 | −0,0292 |
| impar, Y = ±½, SU(8) | +0,0629 | +0,0294 | +0,0018 | **−0,059** |

- **La D del valle no ayuda.** En x = 0,42 las tres masas de la terna vuelven a sumar −0,0327. Sus productos con los encendidos son cero.
- **Los 0,08 de diferencia entre frenos** no salen de ningún sitio: en el valle no hay freno.
- Siete tablas de (2,2) son negativas en x = 0,42. El impar cruza cero en x ≈ 0,21, por interpolación.

## 5. El triángulo neutro

Datos de build-exactmin (2fe73f69), función 5: los campos 132, 133 y 137.

- Mis masas exactas dan (−0,0187 − 0,0309 − 0,0309) ÷ 3 = −0,0268. Su curva da −0,00245 ÷ 0,091 = −0,0269. *Dos programas distintos.* `numerical`
- **No hay barrera.** La energía baja desde t = 0 con cualquier fase, t = g² x. En la fase de 30 grados ya es un taquión en t = 1,6, y no en 0,87.
- El valle contiene uno de los tres, el 132. En el valle los otros dos siguen negativos, −0,019. *Ningún encendido les da masa.* Por A3 no puede ser un reposo.

## 6. De dónde sale −0,0327

Por piezas, en U = 0,0021 g² M_s². Regla; la exacta suma −15,5 U. `numerical`

| campo | fuerzas | productos | traza | impares | suma |
|---|---:|---:|---:|---:|---:|
| H | −4 | 0 | −1,33 | −2,67 | −8 |
| (4,2,1) | −2 | 0 | +0,67 | +1,33 | 0 |
| (4,1,2) | −2 | 0 | +0,67 | +1,33 | 0 |
| **suma** | **−8** | 0 | 0 | 0 | **−8** |

- La traza suma cero porque es proporcional a la carga. `symbolic`
- Los impares suman cero aquí. En general no lo he demostrado.
- Los tres campos son del cajón 0 y del plano 3, y sus cargas suman cero. *Eso es un triángulo exacto*, con carga de nuestras fuerzas. `symbolic`

**¿Qué haría falta para un Higgs ligero?** Que la pendiente del triángulo que contiene a H fuera cero. Esa pendiente solo depende de la función de energía del triángulo, y build-exactmin halló nueve en los triángulos neutros. Las pendientes conocidas son −0,027, −0,011, cerca de 0, +0,005 y hasta +0,048. El caso cercano a 0 está en la 81, −0,0002, que es cero dentro del error, aunque ese camino acaba en un taquión. *Ser cero sería una propiedad del tipo de triángulo, no un ajuste.* `conjecture` que haya una razón.

## 7. Qué se lleva a las cuerdas 48, 49, 61, 62, 71 y 72

Con la regla, en el origen. Las seis dan los mismos números. `numerical`

| | E35 | las seis |
|---|---|---|
| fuerza que guarda el color | SU(4) | **SU(6)** |
| impide subir todo lo nuestro con D | la terna | nada |
| Higgs negativos, estados | 4 | 12 |
| con color negativos, estados | 0 (8 + 8 con masas exactas) | 12 |
| los neutros pueden romper esa fuerza | sí | **no** |

- **La terna no se lleva:** en las seis no hay ninguna suma que lo impida. Es buena noticia.
- **Romper SU(4) tampoco se lleva.** En las seis, los neutros que sienten la SU(6) son seis, todos de tablas 15. En la 61 no pueden compensarse, ni siquiera sin mirar productos. En las otras cinco sale cero con productos. Es el caso de la 70: *el color queda dentro de SU(6)* si solo caen campos ordinarios desde el origen.
- En la esquina t = 4 las masas cambian. El argumento de las cargas sigue: el rango baja, pero no aparece ningún conjugado del 15 entre los campos que ya estaban. No he mirado los nuevos sin masa.

## 8. Límites

- Árbol más masas de un lazo en el origen. x ≤ 0,42.
- Coeficientes de cuatro al azar. El valle no los siente: da igual λ = 1, 3 o 10.
- No encontrar un mínimo dentro no es demostrar que no exista. Lo demostrado es la condición A3.
- Quedan fuera del descenso los neutros que sienten la SU(8) y los campos con carga de SU(4) no neutros.
- El impar se sigue con contacto a primer orden en x.

Elegido: la cuerda, el sitio de nuestras fuerzas, g² = 0,39. Reproducido: nada medido.

## 9. Qué debe tener una cuerda

1. Ningún triángulo neutro que baje hacia un taquión.
2. Si cae un grupo, que lleve un producto de cuatro que no se pueda esquivar, con λ ≥ 2 para una media de −0,05.
3. Los impares sin contacto negativo grande con los campos que caen.
4. La fuerza que guarda el color, con campos neutros en una tabla *y en su conjugada*.

La E35 cumple solo la 4. Las seis del mínimo t = 4 cumplen la 1 y fallan la 4.

## 10. Títulos propuestos

- **R18765** · Un punto en reposo tiene que dar masa por productos a algún campo de cada grupo libre de media negativa; D no basta. `symbolic`
- **R18766** · En la E35 hay 46 productos de tres y 536 de cuatro entre los neutros sin SU(8); el mejor grupo sin productos hasta cinco baja a −0,0357. `numerical`
- **R18767** · La caída de la E35 va a un único valle neutro con F = 0 hasta cuatro campos, sin parar en x ≤ 0,42. `numerical`
- **R18768** · Con los Higgs sueltos la caída de la E35 va al mismo valle y no enciende la fuerza débil. `numerical`
- **R18769** · En ese valle un escalar impar con Y = ±½ y carga de SU(8) se hace negativo en x ≈ 0,21. `numerical`
- **R18770** · El triángulo neutro de la E35 baja sin barrera hasta un taquión; su pendiente exacta es −0,027 por dos vías. `numerical`
- **R18771** · La suma −0,0327 es la pendiente de un triángulo con carga y, en la regla, sale solo de las fuerzas. `numerical`
- **R18772** · En 48, 49, 61, 62, 71 y 72 ningún grupo libre de neutros ordinarios rompe la SU(6) del color. `numerical`
- R18773 y R18774 quedan libres.

## 11. Siguiente paso exacto

Buscar, entre las 90 cuerdas con triángulo neutro, las que cumplen a la vez 1 y 4 de la sección 9: triángulo de una de las cinco formas sanas y color en una fuerza con tabla y conjugada neutras. Son cuentas de cargas, sin integrales. Las 42, 65, 76, 79, 86, 36, 43, 45, 57, 60 y 67 son las primeras.

## 12. Líneas para el mapa

- **E35** (y 46, 59) · apartada · cae por un valle neutro sin freno y enciende un escalar eléctrico; su triángulo acaba en un taquión
- 48, 49, 61, 62, 71, 72 · abiertas, más débiles · mínimo exacto en t = 4, pero el color no sale de SU(6) con campos ordinarios
- Higgs ligero por triángulo de pendiente cero · idea

## A. A mano, antes de calcular

E35 es la cuerda 35 de las 115, una operación de orden doce. Masas² en g² M_s², x = Σφ² en M_s².

**A1. Condiciones de paso.**

- (a) punto con todas las primeras derivadas a cero;
- (b) enteros el color SU(3), la carga eléctrica y la SU(8) que confina;
- (c) todo otro escalar ≥ 0 allí, con margen 0,002 (el error de las masas exactas);
- (d) la pareja de Higgs en cero o un poco negativa: entre −0,005 y +0,002;
- (e) x ≤ 0,42, donde vale el cuarto orden. Si el freno es un producto de cuatro, con coeficiente λ elegido, digo para qué λ se cumple. Lo natural es λ entre 0,3 y 3.

**A2. Qué puede frenar.** La energía de árbol es ½ D² + Σ|F|². Sea W la suma de productos permitidos; F_a es la derivada de W respecto del campo a.

- producto de tres: F² crece como φ⁴;
- producto de cuatro: F² crece como φ⁶;
- producto de cinco: F² crece como φ⁸.

Un grupo *libre* tiene D = 0 y todas las F = 0. Nada de eso lo frena, y un lazo tampoco (build-stopfall).

**A3. La condición de reposo.** En un punto quieto, con D reajustada, cada campo j pesa

    M_j² = m_j² + p_j · D + K_j,   con K_j ≥ 0 la parte de F.

Tomo un grupo libre G con pesos u_j y cargas que suman cero. Sumo:

    Σ u_j M_j² = media(G) + Σ u_j K_j.

D ha desaparecido. Si la media es negativa y ningún campo de G recibe K de los encendidos, algún M_j² es negativo. Luego:

*Un punto en reposo tiene que dar masa, con productos, a algún campo de cada grupo libre que baja.* Es necesario. `symbolic`

**A4. Consecuencia para los encendidos.** Ellos tienen M² = 0. Si fueran un grupo libre, su media sería cero. Como bajan, tienen que llevar dentro un producto distinto de cero. *El conjunto en reposo nunca es libre.*

**A5. Tamaño.** Cuatro campos a, b, c, d con cargas de suma cero forman por sí solos un grupo con D = 0. Si W = λ g² a b c d ÷ M_s y la media es −μ:

    V = −μ g² x + 4 λ² g⁴ (x ÷ 4)³

    x = 4 · √(μ ÷ (3 λ² g²))

Con g² = 0,39 y μ = 0,04, x = 0,74 ÷ λ. Para x ≤ 0,42 hace falta λ ≥ 1,8. Un producto de *tres* que se encienda para mucho antes: V = −μ g² x + 3 g² (x ÷ 3)², x = 3μ ÷ 2 = 0,06. `symbolic` las fórmulas; los acoplos de tres, de tamaño g.

**A6. Qué cierra la E35.** Si hay un grupo libre a todo orden que baja, y los encendidos no pueden dar masa a ninguno de sus campos, no hay reposo. Pregunta 1: los productos de tres, cuatro y cinco. Pregunta 2: el peor grupo libre hasta ese orden.

**A7. Apuesta.** Hay grupos libres hasta orden cinco que bajan. El mejor grupo de build-higgslift (−0,0384) tiene algún producto de cuatro. Un conjunto en reposo existe en la cuenta de árbol, pero con algo nuestro negativo.
