# build-noright: una cuerda sin fuerza de la derecha que no caiga

1. **Qué se ha construido.** El examen conjunto de las cuerdas con candado y sin fuerza de la derecha: familias, caída y qué se enciende primero. Y el retrato de las dos que más se acercan, **13:3** y **12:1**.
2. **Qué cambia.** *Ninguna pasa todo: no hay D21 y la base sigue siendo 10:19.* Pero una condición de diseño se retira: pedir las tres familias en la misma mitad choca con no caer. De 48 cuerdas con las familias juntas, las 48 caen.
3. **Nuevo:** ese choque, medido también con una predicción escrita antes. En cinco de las que no caen, 10:19 entre ellas, la masa de top a primer orden con un Higgs corriente nace solo en la mitad que tiene *una* familia. Y en 12:1 y 13:3 bottom y tau piden un campo de la división y el top no. **Comprobación:** los recuentos de caída de las 12 ya miradas en build-topgap y las masas del Modelo Estándar a la escala de la cuerda.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18435 a R18439 y R18530 a R18536, solo propuestas. Un autor, sin lector. Datos: `data/build_noright.txt`. Código: `scripts/build_noright.py`.

## Para el propietario, por pasos

**Paso 1. Qué buscábamos.** La cuerda se divide en dos para quitar las supercompañeras. Cada partícula nace en una de las dos mitades. Queríamos una cuerda con cuatro cosas a la vez:

1. sin fuerza de la derecha, para que el top se separe del bottom y del tau;
2. las tres familias en la misma mitad, para que se mezclen;
3. que su energía no caiga;
4. que lo primero que se encienda no lleve color.

**Paso 2. El resultado.** Hay 26 cuerdas con lo primero. Van en parejas espejo: son 13 distintas.

| condición | cumplen, de 13 |
|---|---:|
| tres familias en la misma mitad | 4 |
| no cae de ninguna manera | 1 |
| lo primero que se enciende es neutro | 7 |
| las tres a la vez | **0** |

**Paso 3. Por qué no sale.** Dos condiciones se estorban. Junté todas las cuerdas con candado que tenemos pasadas por la prueba de la caída:

| familias | cuerdas distintas | no caen |
|---|---:|---:|
| las tres en la misma mitad | 48 | **0** |
| repartidas entre las dos | 41 | 9 |

*No es casualidad de la lista.* Escribí la predicción, la subí y luego miré 29 cuerdas nuevas. Entre las 16 con familias juntas no se salvó ninguna. Entre las 13 repartidas se salvaron cuatro. No sé demostrar por qué.

**Paso 4. Repartidas puede ser mejor.** Seis de las nueve que no caen reparten las familias 2 + 1: dos en una mitad y una en la otra. Miré dónde nace la masa del top, con un Higgs corriente y a primer orden:

- en cinco de las seis, **solo en la mitad de la familia sola**: 10:19, 9:18, 3:1, 16:17 y 17:20;
- en la sexta, 0:14, en las dos.

O sea, una familia pesada apartada de otras dos. *Es la forma que vemos:* la tercera familia pesa mucho y se mezcla poco. Para mezclarla con las otras hace falta un escalar de la división, de tamaño x. La mezcla medida, V_cb = 0,04, pediría x cerca de 0,04. *El recuento está hecho; el valor de x es una idea por comprobar.* Un defecto sigue: bottom sale del mismo orden que el top.

**Paso 5. La sorpresa.** En 12:1 y 13:3 el reparto es otro, y muy limpio:

- en una mitad nacen todos los Q, los u y los e;
- en la otra, todos los d corrientes y los tres L ligeros.

La masa del top une dos partículas de la misma mitad. La del bottom y la del tau unen una de cada mitad. Eso exige un campo que cambie de mitad, un *escalar de la división*:

    masa del top     ~  Higgs
    masa del bottom  ~  Higgs × x
    masa del tau     ~  Higgs × x

Aquí x es el tamaño de ese campo, en unidades de la cuerda. Con las masas medidas, llevadas a esa escala, bottom ÷ top = 0,014 y tau ÷ top = 0,024. *Con un campo pequeño bastaría para los dos.* Ninguna familia escapa: la regla vale para las tres.

**Paso 6. El precio.** El mismo campo x hace dos trabajos más:

1. da masa a nueve parejas de quarks de más, las d;
2. rompe una fuerza SU(4) que contiene el color. Los campos corrientes la dejan entera.

Si todo eso ocurre a x = 0,014, las tres fuerzas ya no se juntan: fallan por 3,5. Sin atar los tamaños sí se juntan, pero eligiendo masas. *Un solo campo pequeño no sirve para las tres cosas.*

**Paso 7. Las dos candidatas.**

- **12:1** no cae, pero lo primero que enciende lleva color y electricidad. No tiene cura con un solo campo neutro. *Cerrada como vacío propio.*
- **13:3** enciende primero neutros, y por ese camino no cae. Pero en el punto vacío hay 36 parejas de campos que sí bajan. Queda *abierta, en reserva*.

**Paso 8. Qué decisión permite.** La base sigue siendo 10:19. La condición «familias en la misma mitad» deja de filtrar: el reparto 2 + 1 de 10:19 pasa de defecto a posible ventaja. Hay cuatro cuerdas nuevas que no caen: 0:14, 3:1, 16:17 y 17:20, todas con reparto 2 + 1. *Tienen fuerza de la derecha y candado, con SU(6).*

Mapa:

- 12:1 · **cerrada como vacío propio** · no cae, pero enciende color
- 13:3 · **abierta, en reserva** · separa top de bottom y tau por la mitad; falta la caída por parejas y las fuerzas
- 12:0, 13:0, 13:1, 13:2 · apartadas · familias juntas, y caen
- 3:1, 16:17, 17:20 · **abiertas** · no caen; una sola familia pesada a primer orden; fuerzas sin mirar
- 0:14 · abierta, sin prisa · no cae; masas a primer orden en las dos mitades

## 1. Las 13 cuerdas, una a una (`numerical`)

Cada fila es una cuerda y su espejo. Entre paréntesis, familias netas en la mitad 0 y en la 1. «Parejas»: un neutro y un escalar de la división que bajan solos. «Plana»: grupos de la división que bajan por alguna dirección de neutros con D = F = 0; programa entero, cerrado en todas menos en 13:2, que viene de la búsqueda de build-topgap. «Primero»: grupo de campos sin carga total con la menor masa² media, por la regla de signos de build-choose, en g² M_s².

| cuerda | familias | parejas | plana | primero |
|---|---|---:|---|---|
| 12:0 | juntas (0,3) | 40 | 8 de 8 | débil, −0,038 |
| 13:0 | juntas (0,3) | 64 | 14 de 14 | **neutro**, −0,021 |
| 13:1 | juntas (0,3) | 84 | 20 de 20 | débil y carga, −0,024 |
| 13:2 | juntas (0,3) | sí | sí | **neutro**, −0,016; sin top |
| **12:1** | Q,u,e (0,3); d,L (12,−9) | **0** | **0** | color, −0,030 |
| **13:3** | como 12:1 | 36 | **0** | **neutro**, −0,030 |
| 13:4 | (2,1) | 208 | 22 de 26 | **neutro**, −0,017 |
| 13:10 | (1,2) | 128 | 30 de 30 | débil, −0,008 |
| 13:11 | (1,2) | 96 | 30 de 30 | débil y carga, −0,029 |
| 13:12 | Q,L (1,2); u,d,e (3,0) | 152 | 28 de 28 | carga y color, −0,038 |
| 10:4 | Q,L (3,0); u,d,e (1,2) | 132 | 26 de 26 | **neutro**, −0,042 |
| 16:13 | Q,u,e (3,0); d,L (−3,6) | 112 | 20 de 20 | **neutro**, −0,030 |
| 16:14 | como 16:13 | 112 | 16 de 20 | **neutro**, −0,013 |

- **Comparación con las 34 que tienen fuerza de la derecha.** Allí no caen 4 de 34 (12 %); aquí 1 de 13 (8 %). *Con tan pocas, es lo mismo:* la fuerza de la derecha no decide la caída.
- **Recuento corregido.** build-topgap contaba 12 contenidos; son 13 cuerdas distintas: 16:14 no es igual que 16:13, y 13:1 y 13:2 comparten grupo y contenido pero no masas.
- **Las que cumplen todo menos una:** 13:0 y 13:2, que pierden la caída. 13:2 además no tiene top. 12:1 y 13:3 pierden dos: la misma mitad, y el color o las parejas.
- **13:0 no se salva por su camino.** Sus cuatro neutros dan a dos escalares de la división una masa² de árbol de −0,66 y −0,59 por φ². *Su propia dirección es la que cae.*

## 2. El choque entre familias juntas y no caer (`numerical`; sin demostración)

**Muestra:** las cuerdas con candado ya pasadas por la prueba, sin repetir espejos. Son 8 de build-choose y 26 de build-nofall, con fuerza de la derecha; 13 volteadas de build-onesix; 9:20; las 13 de aquí; y 29 con SU(6) × SU(2), nuevas.

| reparto | cuerdas | sin ninguna caída | sin caída plana |
|---|---:|---:|---:|
| juntas, (3,0) o (0,3) | 48 | 0 | 2 (4:1 y 6:1) |
| el mismo para todas, (2,1) o (4,−1) | 14 | 8 | 12 |
| otro | 27 | 1 (12:1) | 2 (12:1 y 13:3) |

- **La predicción** se subió antes de calcular (fafa110b). Decía dos cosas. *Que las no caídas serían todas repartidas:* se cumple, 4 de 4. *Que todas las juntas caerían por una dirección plana:* **falla en dos.** 4:1 y 6:1 caen solo por parejas, con 32 y 16.
- **Dos sin decidir** en la prueba plana, 1:8 y 15:13, cuentan como caídas porque caen por parejas.
- **Cautela.** Las cuerdas no son independientes: salen de 20 madres parecidas. No doy probabilidad.
- **Qué se sabe por sumas.** En una dirección con D = 0, la masa² de un escalar φ de la división es Σ u · K, con K = p · p_φ ÷ 2 + c. Como Σ u · p = 0, *las cargas desaparecen y solo queda Σ u · c*, donde c depende solo de las etiquetas de la derecha y de las vueltas. Sin contar F, no caer equivale a que exista una carga y tal que c + y · p ≥ 0 para todos los neutros. `symbolic`
- **Qué falta.** Ligar esa carga y al reparto de las familias. Mi idea: si todas las familias nacen en la mitad dividida, esa mitad no puede hacerse pesada entera, porque tres familias no tienen pareja. Eso prohíbe subirla toda, pero *no obliga a bajar ningún escalar*. No es una demostración. `conjecture`

**Dónde nacen las masas de primer orden** con un Higgs corriente, sin campos con ochos: productos en la mitad 0 y en la 1. `numerical`

| no caen | familias netas (0, 1) | up | down | leptón |
|---|---|---|---|---|
| **10:19** | 2, 1 | 0, 5 | 4, 7 | 0, 6 |
| 9:18 | 2, 1 | 0, 5 | 0, 7 | 2, 6 |
| **3:1, 16:17 y 17:20** | 2, 1 | 0, 4 | 0, 6 | 0, 2 |
| 0:14 | 2, 1 | 2, 4 | 4, 6 | 4, 2 |
| 8:20 | 4, −1 | 0, 3 | 0, 5 | 2, 3 |
| 15:1 | 4, −1 | 4, 1 | 4, 4 | 4, 0 |

- En la mitad 1 hay también parejas de más: en 10:19, tres Q y dos espejos. *La familia sola es la mezcla que quede ligera,* y no he comprobado que conserve la masa de primer orden.
- En 3:1, 16:17 y 17:20 top, bottom y tau nacen los tres ahí. Las otras dos familias no tienen ninguna masa de primer orden con un Higgs corriente.
- Con un Higgs de la división hay productos que unen las dos mitades, en las ocho. De ahí saldría la mezcla.

## 3. La regla de la mitad en 12:1 y 13:3

**Contenido** sin campos con ochos, izquierdos, por mitad (0, 1): `numerical`

| | Q | u | e | d | L | espejos de Q | de d | de L |
|---|---|---|---|---|---|---|---|---|
| 12:1 y 13:3 | 0, 5 | 0, 3 | 0, 3 | **12, 0** | **12, 1** | 0, 2 | 0, 9 | 0, 10 |

- El L de la mitad 1 tiene su pareja en la misma mitad, con masa a primer orden. Quedan doce L contra nueve espejos: **tres L ligeros, todos de la mitad 0.**
- **La regla** (`symbolic`, a todo orden mientras los escalares de la división estén apagados). La mitad es un signo que todo producto conserva:
  - Q · u · H_u, con el H_u corriente: permitido. Seis productos de primer orden.
  - Q · d · H_d y L · e · H_d, con Higgs corriente: *prohibidos*. Hace falta un número impar de escalares de la división.
  - parejas d con d̄ y L con L̄ de más: también impar.
  - L · ν · H_u con ν de la mitad 0: permitido.
- **Recuento de primer orden:** ningún producto Q d con un Higgs corriente en ninguna de las dos. En 12:1 hay 24 con un Higgs *de la división*. En 13:3 hay 8 de L e.

**Cuántos neutros pide cada masa,** solo por cargas de la izquierda y vueltas; uno de ellos es de la división: `numerical`, condición necesaria

| | 12:1 | 13:3 |
|---|---|---|
| tau y demás leptones | 1 | 1 |
| bottom y demás d | 2 | 1 en 8 casos, 2 en 44 |
| parejas d de más | 2 | 1 en 8 casos, 2 en 96 |
| parejas L de más | 2 | 1 en 8 casos, 2 en 96 |
| L ν H_u | 1 | 0 en 16 casos, 1 en los demás |
| ν con ν, mitad 0 | 1 en 160 pares | 1 en 176 pares |

El tau pide uno y el bottom casi siempre dos. *Va en el sentido de los datos,* que dan tau ÷ bottom = 1,65 a esa escala. `heuristic`

**El orden de las nueve masas.** Los tres up no llevan x; los tres d y los tres leptones, todos sí. Charm y up siguen necesitando otra razón: esta regla no distingue familias. *No he calculado los nueve órdenes:* mi programa de build-topgap no sigue escalares de la división.

**Neutrinos sin M_R.** Los ν de la mitad 0 tienen producto con L y H_u, y masa entre ellos con un neutro. Si ese neutro vale 0,2 M_s, los ν pesan unos 6 · 10¹⁶ GeV. Con un acoplo de 0,2 harían falta 2 · 10¹³ GeV. **El neutrino saldría unas 2500 veces demasiado ligero.** `heuristic`

**Medias cargas con fuerza débil.** En 13:3 los dos (2;8) no reciben masa a primer orden de ningún 28. Por cargas la permite un neutro más, entre dos ochos distintos. `numerical`. En 12:1 no lo he mirado.

## 4. La fuerza SU(4) que queda, y las tres fuerzas

- Con todos los neutros corrientes encendidos y D = 0, quedan las 12 raíces de SU(4). De los neutros de la división, 24 la rompen, en las dos cuerdas. `numerical`
- Esa SU(4) no junta quark y leptón. Su 4̄ es un d y un neutro. Su 6 es un u y un d̄ de más. Los seis bosones que sobran llevan color y carga 1/3.
- Las fuerzas, a un lazo, k_Y = 5/3, sin campos con ochos ni escalares, hasta 3 · 10¹⁷ GeV. Las dos parejas Q llevan masa libre:

| qué pesa x veces la escala de la cuerda | x = 1 | 0,1 | 0,014 | 0,001 |
|---|---:|---:|---:|---:|
| nueve d, nueve L y los seis bosones | 2,5 | 3,0 | **3,5** | 4,1 |
| nueve d y los bosones | 2,5 | 2,1 | 1,8 | 1,3 |
| nueve d y nueve L | 2,5 | 2,5 | 2,5 | 2,5 |

El número es cuánto falla 1 ÷ α. `numerical`

- **Con masas libres el fallo es 0,0,** con 1 ÷ α = 32: bastan d más ligeros que los L, y las parejas Q. Son dos masas elegidas, dos condiciones, nada reproducido.
- *Así que x = 0,014 no puede ser a la vez la escala de SU(4), la de las parejas y la razón bottom ÷ top.* Salida sin mirar: dos escalares de la división, uno grande que rompa SU(4) y dé masa a los d, y otro pequeño en el Higgs.

## 5. Quién se enciende en 12:1 y 13:3 (`numerical`, regla de signos)

- **12:1.** El grupo más empinado tiene cuatro campos: (3̄,1), dos (3,2) y un neutro, media −0,030. Los neutros solos dan −0,021. Ninguno de los cuatro tiene producto de primer orden con un neutro. *La suma de sus masas² es negativa, así que ningún término D lo cura.*
- **13:3.** Los neutros dan −0,0304. Con al menos un quinto de color, −0,0288. *El margen es menor que el error de la regla, que acierta el signo en 310 de 353 grupos.* Las masas exactas no están hechas.
- **En el camino propio de 13:3** la masa² de árbol de los 24 grupos de la división es exactamente cero. La de un lazo es cero en dos y positiva en los demás. No cae, pero *tampoco se enciende sola la x que bottom y tau necesitan.* En 12:1, en cambio, dos de esos grupos son negativos, −0,017.

## 6. Al lado de 10:19 y 9:20

| | **10:19** | 9:20 | 12:1 | 13:3 |
|---|---|---|---|---|
| top de primer orden | solo en la mitad de una familia | sin mirar | en la de los tres u | igual |
| fuerza de la derecha | sí | sí | **no** | **no** |
| familias por mitad | (2,1) | (3,0) | u (0,3), d (12,−9) | igual |
| no cae | **sí** | no, 64 parejas | **sí** | por su camino sí; 36 parejas |
| primero | neutro; (4,1,2) a −0,031 | **neutro** | color | **neutro**, por poco |
| top aparte de bottom y tau | no | sin mirar | **sí, por la mitad** | **sí, por la mitad** |
| fuerzas, masas libres | 0,0 | sin mirar | 0,0 | 0,0 |
| fuerzas, x atada a bottom ÷ top | no aplica | no aplica | 3,5 | 3,5 |
| fuerza de color de más | SU(4), la rompe el (4,1,2) | SU(4) | SU(4), solo la división | igual |

10:19 y 9:20, de build-nofall, build-eleven y build-topgap. El «primero» de 10:19 es mío, solo entre neutros; con todos los campos lo lleva build-whofirst. **D21 no se asigna.**

## 7. Las otras listas del encargo

- **La lista de 19:5** (lista 19): 28 cuerdas limpias, 10 con candado. *Las 10 conservan la fuerza de la derecha.* No hay ninguna con la que repetir el examen.
- **Madres sin dividir:** la lista guardada tiene 147 filas y solo 20 están divididas. El giro que da 12:1 y 13:3 (primer número 151 o 153) sale en dos filas de las 147, y las dos ya están divididas: son la 12 y la 13. *No he mirado si las otras 127 son nuevas o repiten alguna de las 20.* No abro ninguna: no tengo razón para preferir una.

## 8. Lo que no está hecho

1. Las masas de un lazo son de la regla de signos, no exactas.
2. La caída solo se mira con neutros corrientes encendidos y un escalar de la división cada vez, a cuarto orden. No cubro cancelaciones entre dos productos de F.
3. En varias filas de «primero» la búsqueda con color o con débil se cortó a los 300 pasos; están marcadas en los datos. En 12:1 no afecta: ya gana el color.
4. Los productos con un escalar de la división más allá del primer orden son solo por cargas.

## 9. Títulos propuestos para el registro

- **R18435** (`numerical`): Of the 13 mirror pairs with the SU(8) lock and no right-handed force, four have the three families in one half, one (12:1) has no tree-level fall, seven turn on neutral fields first, and none has all three.
- **R18436** (`numerical`): In 48 of 48 examined strings with the lock whose three families come from one half of the division, the tree-level energy falls at fourth order; nine of 41 with split families do not fall.
- **R18437** (`numerical`): Strings 0:14, 3:1, 16:17 and 17:20 have no falling pair and no falling flat neutral direction.
- **R18438** (`symbolic`): Along a direction with D = 0 the tree mass of a division scalar depends only on right-moving labels: the charges cancel.
- **R18439** (`numerical`): In 12:1 and 13:3 all Q, u, e come from one half and all d from the other, and the three light L from the half of the d.
- **R18530** (`symbolic`, given R18439): In 12:1 and 13:3 bottom, tau and all down and lepton masses with an ordinary Higgs need an odd number of division scalars; the up masses do not.
- **R18531** (`numerical`): In 12:1 and 13:3 the ordinary neutral fields with D = 0 leave an SU(4) that contains colour; neutral division scalars can break it.
- **R18532** (`numerical`): If nine d pairs, nine L pairs and the SU(4) bosons weigh 0.014 of the string scale, the forces miss by 3.5; with free masses by 0.0.
- **R18533** (`numerical`): In 12:1 the steepest group by the sign rule breaks colour, and no single neutral field cures it at first order.
- **R18534** (`numerical`): In 13:3 the steepest neutral group leaves all 24 division multiplets without tree mass; by the sign rule none of them is negative.
- **R18535** (`heuristic`): In 13:3 light neutrinos come out about 2500 times too light.
- **R18536** (`numerical`): List 19 has no string with the lock and without a right-handed force.

- **R18537** (`numerical`): In 10:19, 9:18, 3:1, 16:17 and 17:20 every first-order up mass with an ordinary Higgs comes from the half of the division that holds one net family.
- **R18538** (`numerical`): In 3:1, 16:17 and 17:20 the same holds for the down and lepton masses.

## Siguiente paso exacto

1. En 10:19, con los campos que build-base encienda: ¿sigue la familia ligera de la mitad 1 con su masa de primer orden? Y ¿cuánto vale x si V_cb = 0,04? Después lo mismo en 3:1, 16:17 y 17:20, con sus fuerzas.
2. En 13:3: buscar dos escalares de la división con D = F = 0, uno que rompa SU(4) y otro en el Higgs, y repetir las fuerzas con dos tamaños.
3. Solo si 2 sale: masas exactas de 13:3, para ver si los neutros ganan de verdad al color.
