# build-onelaw: una sola raíz perdida dice qué cargas pueden ir sueltas

1. **Qué se ha construido.** El elemento de orden seis que une los dos pasos de 9:0; las cuatro cuerdas con y sin el 2, con y sin el 3; y cuerdas nuevas diseñadas al revés, con *un solo paso de orden seis* que ata los sextos de carga a tres fuerzas ocultas, SU(6), SU(3) y SU(2).
2. **Qué cambia.** El 2 y el 3 no hacen lo mismo: el 2 separa color y fuerza débil y quita las supercompañeras; el 3 borra las cargas en tercios. Y *queda retirado mi siguiente paso de build-tristep*: un paso que ata cargas de ese modo nunca deja tres familias enteras sin tocar. Cuatro fichas hermanas, 11:9, 11:10, 11:15 y 11:16, evitan el choque que tumba 9:0 igual que ya hacía 11:0.
3. **Nuevo:** que los dos pasos son el cubo y el cuadrado del mismo elemento; el reparto de trabajos; el diseño de orden seis. **Comprobación:** que la carga entera se lee con una raíz perdida, y los candados de orden dos y tres por separado, que ya estaban en build-noexo y build-lock3; que el 2 quite las supercompañeras, en build-nolock.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18420 a R18429, solo propuestas. Un autor, sin lector; nivel árbol. Código: `scripts/build_onelaw.py`, `scripts/build_sixstep.py` (en la rama build-excess, `build_six.py`; renombrado al integrar porque ese nombre es de un programa del 31 de diciembre). Salidas: `data/build_onelaw.txt`.

---

## Página para el propietario

**Paso 1. Lo que se ve en la naturaleza.** Ninguna partícula suelta tiene carga 1/3. Los tercios van siempre con color. Con el color contado como 0, 1 o 2:

    carga + color ÷ 3  =  número entero

**Paso 2. De dónde sale en la cuerda.** Hubo una fuerza que unía el color con la fuerza débil. Se rompió, y de ella queda una flecha x en la red. Para cualquier estado, con momento p,

    carga + color ÷ 3  =  p · x

La carga es entera cuando p · x es entero. *Solo un paso que corte esa flecha puede crear cargas raras.*

**Paso 3. Cada paso corta la flecha por su número.**

- el paso de orden 2 la corta por la mitad: aparecen medios;
- el paso de orden 3 la corta en tercios: aparecen tercios;
- los dos juntos, 2 × 3 = 6: aparecen sextos.

Una sola operación g los recoge todos. Su cubo ve los medios; su cuadrado ve los tercios.

**Paso 4. Las cuatro cuerdas.** He construido 9:0 (punto N30) con y sin cada uno:

| | familias completas | supercompañeras | fuerzas separadas | cargas raras |
|---|---:|---|---|---|
| sin el 2 | 6 | sí | no: SO(10) | ninguna |
| **9:0, nuestra base** | **3** | no | sí | medias, *siempre encerradas* |
| con medios y tercios | 0 | no | sí | sextos; los tercios, *sueltos* |
| solo con tercios | 0 | sí | no del todo | tercios sueltos |

**Paso 5. El trabajo del 2.** En esta cuerda un único paso de orden dos hace cuatro cosas a la vez:

1. separa el color de la fuerza débil;
2. deja 6 ÷ 2 = 3 familias;
3. quita las supercompañeras;
4. encierra las medias cargas en SU(8).

Lo tercero tiene una lectura sencilla. El paso cuenta con un signo contrario a los bosones y a los fermiones. Donde un bosón pasa, su supercompañero no pasa, y al revés.

**Paso 6. El trabajo del 3.** Dividir por g² borra todo lo que lleva tercios sueltos. Las partículas normales no lo notan, así que no se pierde ninguna, y aparecen otras nuevas: de 0 familias se pasa a 3. Dividir además por g³ lleva de 3 a 6 y vuelve a juntar las fuerzas.

    0 → 3 → 6

**Paso 7. Qué se vería.** En 9:0, ninguna carga fraccionaria libre, a ninguna energía. Lo más ligero que contiene media carga es una pareja de ochos atada por SU(8), con carga total 0 o ±1. En la cuerda sin el 3, una carga 1/3 suelta sería estable.

**Paso 8. Los dobletes que tumban 9:0.** Dentro de 9:0 no hay arreglo con g. Esos dobletes son justo los estados con g³ = −1. Se pueden echar dividiendo por g³, pero entonces vuelven las supercompañeras, las seis familias y SO(10). *La salida es cambiar de hermana:* quitar las supercompañeras con una operación que tenga su propio desplazamiento. En 11:9 ya no hay ningún choque peligroso.

**Paso 9. Diseñar al revés.** Si 2 y 3 son partes de un 6, se puede poner *un solo paso de orden 6*. Lo he construido. Corta a la vez la flecha visible x y una oculta y, en sentidos contrarios, y cierra solo: no hay que ajustar nada. Cada sexto de carga va con una carga oculta. De 19 044 cuerdas así, ninguna da justo tres familias limpias. La que más se acerca da tres familias completas y, de más, tres dobletes de quarks y tres de leptones. *El 6 de un golpe es posible, pero reparte mal las familias.*

---

## 1. El elemento

Q es la flecha de la carga eléctrica y C la del color ÷ 3.

    x = Q + C,   x · x = 4/3 + 2/3 = 2

x es una raíz del primer E8, y da 0 módulo 1 sobre la red entera. `symbolic`, comprobado sobre sus 552 raíces y sus clases.

| | giro V | paso W (orden 2) | división s | paso T (orden 3) |
|---|---|---|---|---|
| producto con x | 0 | 1/2 | 0 | 1/3 (9:0), 2/3 (10:0) |
| producto con y = ochos ÷ 2 | 0 | 1/2 | 0 | 0 |

y es la raíz de E7 que W pierde. En el cajón (b, k) de W y T, con el signo de T de 9:0:

    Q + color/3 = b/2 + k/3      (mod 1)
    Q + color/3 + ochos/2 = k/3  (mod 1)

- g = exp 2πi (p · x). g³ = (−1)^b = (−1)^ochos. g² es el cajón de T.
- *Corrige la fórmula del encargo:* no es k/6 con los ochos sumados. Los sextos están en Q + color/3; al sumar los ochos solo quedan tercios.
- **9:0 = X dividida por g²**, con X la cuerda sin el tres. **Sin el 2 = 9:0 dividida por g³.** Todo sale de X y g. `symbolic`, y las cuatro construidas aparte: `numerical`

**Con el Modelo Estándar.** Q = T₃ + Y, así que g = exp 2πi (color/3 + T₃ + Y): el centro de SU(3), por el de SU(2), por una vuelta de hipercarga. Es el elemento de orden seis que no mueve ninguna partícula conocida. Que el grupo verdadero pueda ser SU(3) × SU(2) × U(1) dividido por un trozo de él, y que los experimentos de hoy no lo decidan, está en [1705.01853](https://arxiv.org/abs/1705.01853) (abierto solo el resumen). Nuestro: en 9:0 el trozo de orden tres vale 1 para todo, y el de orden dos es el centro de SU(8).

**¿Toca los planos que giran?** No. g vive en el lado izquierdo; el giro (1,1,2)/6, en el derecho. Se parecen en la forma "tres más uno" (exp 2πi Q da lo mismo en tres colores y 1 en el leptón), pero *no son el mismo operador* y no he encontrado nada que los ate. `symbolic` lo primero

**¿Por qué hacen falta los dos?** Sin el 2 las fuerzas no se separan. Sin dividir por g², hay tercios sueltos y ninguna familia entera. Pero son papeles opuestos: el 2 *se pone*, el 3 *se quita*. No hay una razón aquí para que el mundo necesite ambos; solo qué falla con cada uno.

## 2. La tabla

| | 9:0 | sin el 2 | sin el 3 (X) | sin ninguno |
|---|---|---|---|---|
| fuerzas (N30) | SU(4), SU(2)², SU(3), SU(8) | SO(10), SU(4), SU(2), E7 | SU(6), SU(3), SU(2)², SU(8) | SU(7), SU(3)², SU(2), E7 |
| fermiones, escalares, vectores | 444, 764, 78 | 808, 1256, 180 | 580, 752, 96 | 828, 1292, 182 |
| supersimetría | no | una | no | una |
| taquión | no | no | no | no |
| netos Q, u, d, L, e en N30 | 3, 3, 3, 3, 3 | 6, 6, 6, 6, 6 | 0, 0, 3, 0, 3 | 0, 3, 3, 3, 3 |
| lo mismo en P28 (10:0) | 3, 3, 3, 3, 3 | 6, 6, 6, 6, 6 | 2, 0, 2, 3, 2 | 3, 2, 1, 10, 1 |
| fermiones sin color ni SU(8), con tercios | 0 | 0 | 136 (N30), 145 (P28) | 262, 264 |

`numerical`

- "Sin el 2" quiere decir sin W y sin el signo que W lleva con (−1)^F. Ese signo solo existe si está W.
- **La ley, estado a estado.** Todos los fermiones, escalares y vectores sin masa de las ocho cuerdas: ningún fallo. Por encima, 423 mil vectores izquierdos en N30 y 307 mil en P28, en los 36 cajones sin s: ningún fallo. Con cualquier masa vale porque basta comprobar las flechas de la red y los pasos. `symbolic`

**El 2 quita las supercompañeras.** En 9:0 y 10:0 el desplazamiento de la división s es *cero*: lo único que queda es su signo con W. En el cajón sin girar de N30:

| | 2 p · W |
|---|---|
| 78 vectores y 214 escalares | par |
| 209 fermiones | impar |

En los cajones girados pasa igual, con un medio de diferencia entre bosones y fermiones. Un estado y su supercompañera tienen el mismo p, así que solo pasa uno. `symbolic`, comprobado. *Frase de las 32 que rompe: la supersimetría en el espacio-tiempo.*

## 3. Diseñar al revés

**La cuenta de las partículas normales.** Q, u, d, L y e tienen p · x entero. Luego:

1. Solo viven en el cajón b = 0, k = 0. Contar familias no necesita los demás cajones.
2. Dividir por una potencia de g no borra ninguna: solo añade las del cajón nuevo.
3. Al revés, *un paso que corta x solo puede borrar familias*. Por eso todo paso que separa o ata tiene que partir de una madre con más de tres.

`symbolic`

**Mi siguiente paso de build-tristep queda cerrado, a mano.** Pedía un paso de resto 4 que dejara neutras a las tres familias. El paso lleva un tercio de T₃R, y las parejas derechas (u, d) y (ν, e) tienen cargas de T que difieren en un tercio dentro de cada pareja. *Nunca son neutras las dos mitades.* Una familia completa no puede sobrevivir sin el paso. Concuerda con las 84 reglas y con P28. `symbolic`

**Qué madre hace falta.** Dentro de un diez de SU(5), las fases de Q, u, e bajo un paso con S · x = k/n son 0, k/n, −k/n. De cada diez pasa como mucho uno de los tres. Para tres de cada:

| paso | fases | madre mínima | si las fases se reparten por igual |
|---|---|---:|---:|
| orden 2 | 0, 1/2, 1/2 | 6 | 6 |
| orden 3 | 0, 1/3, 2/3 | 9 | 9 |
| orden 2 × 3 = 6 | 0, 1/6, 5/6 | 9 | 18 |

`symbolic`. Las dos primeras filas ya estaban (build-noexo, build-line3).

**El paso de orden seis con candado.** Un E8 tiene un nudo de marca 6. Cortarlo da SU(3) × SU(2) × SU(6): *nuestras dos fuerzas y una SU(6)*. Sea x la raíz de ese nudo y w su copeso. Hago lo mismo en los dos E8, con signo contrario:

    S = (w/6, −w/6, 0),   S · S = 30/36 + 30/36 = 5/3

- Cierra solo: la condición pide que 6 S² ÷ 2 sea entero, y sale 5.
- S · x = 1/6 y S · y = −1/6, así que S · (x + y) es entero. Si el giro también deja entero (x + y), toda fracción de carga va con p · y.
- **Quién la encierra.** y se lee en el centro de SU(6) × SU(3) × SU(2) del segundo E8, *las tres juntas*. Una partícula ciega a las tres tiene parte oculta cero en ese E8 (las tres llenan sus ocho direcciones), y entonces su carga es entera. `symbolic`
- **Corrección propia:** primero escribí que bastaba SU(6). Es falso. En la cuerda de abajo, 208 de los 392 fermiones con fracción no sienten SU(6). Ciegos a las tres: 0 de 392, y 0 de 586 escalares. `numerical`
- *El candado solo sirve si el giro deja enteras las tres.* Eso pide no tocar el segundo E8 (o casi). Con SU(8), en 9:0, no pasa: allí toda la clase cae en una sola fuerza.

**La cuenta.** Giros que dejan entera SU(5) visible y una SU(7) oculta que contiene y: 126 × 19 × 8 combinaciones, 3174 cierran, por seis signos: 19 044 cuerdas sin supercompañeras. Por el punto 1 basta mirar un cajón de seis. Control: en 40 cuerdas la cuenta corta y el espectro entero coinciden. `numerical`

| netos Q, u, d, L, e | cuerdas | segundo E8 entero |
|---|---:|---|
| los cinco iguales y no cero | **0** | |
| 6, 3, 3, 6, 3 | 6 | no |
| 6, 6, 12, 1, 2 | 8 | sí |
| 3, 3, 6, 5, 1 | 6 | no |
| 2, 2, 6, 2, 2 | 6 | sí |
| Q, u y e todos no cero | 76 | 50 |

El signo común de la mano no se apunta. *Seis fichas con el mismo contenido pueden ser la misma cuerda.*

**La mejor**, (112, 9, 5): sin taquión ni gravitinos, anomalías 0, con 520 fermiones, 708 escalares y 86 vectores. Tres familias completas, más 3 Q y 3 L sin pareja entre las partículas normales. Su pareja está en la materia atada: hay 2 (3,2;6̄) y 4 (3̄,1;6) netos. *Eso es un problema:* SU(6) siente materia que distingue nuestra izquierda de nuestra derecha. Al hacerse fuerte puede romper la fuerza débil a su propia escala, como en 14:0 y 15:0. `numerical` el contenido, `heuristic` la consecuencia. La aparto.

**Los dobletes de la división (LEAD 530).** En 9:0 y 10:0 hay 128 escalares con número impar de ochos. *Los 128 son dobletes débiles*, con carga ±1/2, todos en b = 1. Entre ellos están los que tumban el vacío.

- g² no los toca. g³ vale −1 en ellos: dividir por g³ los echa, al precio del paso 8.
- El choque peligroso tiene p · p = ±5/6. Está en las dos cuerdas: 576 parejas de cada signo en 9:0 y 384 en 10:0 (componentes de doblete y ocho contados aparte). `numerical`
- *Dentro de 9:0 no hay arreglo:* los dobletes y la separación de las fuerzas son el mismo cajón. `symbolic`

**La salida: otra división.** He pasado la misma prueba a las 70 fichas guardadas de las madres 9, 10 y 11. Todas dan tres familias netas. Busco pares neutro–división con p · p = −5/6, el producto de los choques más negativos de build-own (K hasta −1,24).

| Fichas | división con desplazamiento | choques a −5/6 con escalares de la división |
|---|---|---|
| 9:0 y 9:1; 10:0 y 10:2 | 0, o equivalente por recuento | con dobletes débiles |
| **11:0 y 11:4** | 0, o equivalente por recuento | **ninguno** |
| **11:9, 11:10, 11:15, 11:16** | no cero | **ninguno** |
| 9:14 a 9:17 y 9:20 a 9:23 | no cero | solo con estados sin color, sin débil y sin carga (vistas 9:14, 9:20 y 9:23) |
| 9:10 a 9:13 | no cero | con estados de carga ±1/2 (vistas 9:10 a 9:12) |
| las demás | no cero | con dobletes débiles, o sin ellos pero sin mirar con quién |

`numerical`. *Control:* build-choose, por otra vía, también encuentra que 11:0 no cae por parejas y que 9:0 y 10:0 sí.

| | 11:0 | **11:9** | 9:20 |
|---|---|---|---|
| fuerzas ocultas | SU(8) | SU(4), SU(4) | SU(4), SU(4) |
| fermiones, escalares, vectores | 444, 764, 78 | 412, 572, 46 | 380, 404, 42 |
| Q, u, d, L, e (con sus espejos) | 5+2, 5+2, 12+9, 11+8, 5+2 | 5+2, 4+1, 11+8, 12+9, 4+1 | 4+1, **3+0**, 7+4, 8+5, **3+0** |
| Higgs que dan un top a primer orden | 11 | 6 | 3 |
| estados con media carga, y los que no sienten fuerza oculta | 160, 0 | 128, 0 | 96, 0 |
| taquión, gravitino | no | no | no |

`numerical`. *Lo que no dice esta tabla:* no he calculado la amplitud K, ni las masas de un lazo, ni la prueba con varios neutros a la vez, que 11:0 no pasaba. Que falte el choque a −5/6 es una buena señal, no una prueba de vacío.

## 4. Qué se vería

- **9:0.** Los constituyentes con media carga: fermiones (1,1,2;8̄), carga ±1/2, sin masa a nivel árbol en la cuerda y con masa en N30; y los 128 escalares, de masa² 0,088 en unidades de la cuerda en el punto vacío (build-loop20). Nunca salen solos. Lo más ligero con ellos es un par 8–8̄ de carga 0 o ±1, con masa cerca de la escala de SU(8): de 6·10¹² a 10¹⁴ GeV según build-nolock. `heuristic`
- **Restos del universo temprano.** En 9:0 ninguno con carga fraccionaria, porque g³ no deja carga rara en lo que sale de SU(8). `heuristic`, si SU(8) confina. En X habría cargas 1/3 estables; su cantidad depende de la temperatura de recalentamiento y no la calculo.
- **Cómo se descarta.** Una sola carga fraccionaria libre descarta 9:0 y todos los diseños con candado.

## 5. Límites

- En los datos, los gravitinos de las cuerdas sin el 2 salen 6 y 2: son 1 y 1, contados en copias iguales del programa (3 × 2 y 2).
- Nivel árbol. Que SU(8) o SU(6) confinen es una suposición.
- La ley es general para toda cuerda con una raíz x así. El reparto "el 2 hace cuatro cosas" vale para las cuerdas con división de desplazamiento cero (9:0, 10:0, 11:0 y las demás K:0 de la lista), y está comprobado en dos.
- El diseño de orden seis no es una lista completa: pido que el giro deje entera SU(5) visible y una SU(7) oculta, con ocho terceras partes de la lista guardada, y junto por recuento giros que podrían ser distintos.
- En las cuerdas de orden seis, parte de las fuerzas mezcla dos bloques (por ejemplo una SU(4) que contiene la SU(3) oculta) y hay vectores con carga fraccionaria. Hace falta romperlas antes de hablar de nuestro mundo.
- **Errores propios corregidos en este pase.** Mi primera cuenta de familias de orden seis redondeaba 1/6 a 0 y veía familias falsas, y la segunda perdía multiplicidades. La tabla de arriba es la tercera, contrastada con el espectro entero. Las cuentas de build-tristep no cambian: las he repetido con etiquetas exactas.

## 6. Registro propuesto

- **R18420** In 9:0 and 10:0 electric charge plus colour/3 is p.x with x the lost root, W.x = 1/2 and T.x = ±1/3: both steps are powers of one element of order six. `symbolic`, checked on all massless states
- **R18421** 9:0 is its partner X divided by g²; dividing also by g³ gives the supersymmetric SO(10) string with six families. `numerical`
- **R18422** In the strings K:0 the order-two step separates the forces, halves the families, removes the superpartners and locks the half charges. `symbolic`, checked in 9:0 and 10:0
- **R18423** A particle with ordinary charges lives only in the sector b = k = 0; dividing by a power of g removes none. `symbolic`
- **R18424** A step with a third of T3R never leaves a complete family neutral. `symbolic`
- **R18425** The 128 scalars with an odd number of eights in 9:0 and 10:0 are all weak doublets with g³ = −1; dividing by g³ removes them but restores superpartners and six families. `numerical`
- **R18426** The step (w/6, −w/6, 0) at the nodes of mark 6 of both E8 closes by itself and ties every sixth of charge to the hidden SU(6) x SU(3) x SU(2) together, not to SU(6) alone. `symbolic`, checked in three strings
- **R18427** Of 19,044 non-supersymmetric strings with that step, none has five equal nonzero net numbers of Q, u, d, L, e; the nearest has (6, 3, 3, 6, 3). `numerical`
- **R18428** In that string the extra doublets are balanced by chiral matter of the hidden SU(6), which can break the weak force when it grows strong. `numerical` the content, `heuristic` the breaking
- **R18429** Of the 70 stored strings of mothers 9, 10 and 11, six (11:0, 11:4, 11:9, 11:10, 11:15, 11:16) have no product p.p = −5/6 between a neutral scalar and a scalar of the division. `numerical`

## 7. Siguiente paso exacto

Pasar a **11:9** las dos pruebas de build-choose, que son de segundos: el signo de la masa de un lazo de cada escalar y la caída con varios neutros a la vez.

1. Si aguanta más que 11:0 (φ² = 0,43) y su color no baja, 11:9 sustituye a 11:0 como taller.
2. Si no, hacer lo mismo con 9:20, que tiene las familias más limpias.
3. Si fallan las dos, 11:0 sigue siendo la base.

El paso de orden seis de un golpe queda en reserva.

**Líneas para el mapa.** 11:9 · abierta · tres familias, cargas encerradas, sin choque peligroso de parejas; masas sin calcular. 9:20 · abierta · la de familias más limpias; sus choques son con estados neutros. Orden seis (112, 9, 5) · apartada · dobletes de más y SU(6) quiral.
