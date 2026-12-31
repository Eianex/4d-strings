# build-only17 · Los leptones ligeros de la cuerda 17

**Qué se ha construido.** La cuenta que decide la cuerda 17 con su paridad del protón: qué masa necesitan sus leptones extra, qué productos se la dan y qué pieza falta para que las tres fuerzas se encuentren.
**Qué cambia.** La cuerda 17, en su punto guardado, se aparta. *Ninguna masa de los leptones basta.* Le faltan un octeto de color y un triplete débil, y ninguna de sus 72 paridades puede dárselos. La cuerda 0, que también tiene paridad del protón, sí los conserva: es la siguiente.
**Nuevo y conocido.** Nuevo: qué cuerdas conservan octeto y triplete, y los productos de cinco y siete valores. Conocido: la subida de las fuerzas y el freno. **Elegido:** los supercompañeros a 10⁸ GeV y, en la última tabla, las masas. **Calculado:** lo demás.

Una sola autoría, sin lector, nivel árbol. Sin pytest ni Lean. Programa: `scripts/build_only17.py`. La sección 1 se escribió y se subió antes de mirar los productos largos.

## Para el propietario, por pasos

**Paso 1. El hueco.** Con nuestras partículas y nada más, las tres fuerzas llegan a la cuerda con 1/α = 26,4, 32,5 y 34,7. No coinciden: a la primera le faltan entre 6 y 8 unidades.

**Paso 2. Qué lo cierra.** Cada partícula extra baja el 1/α de las fuerzas que siente. Un leptón L baja la primera y la segunda. Un octeto baja solo la tercera; un triplete, solo la segunda. Una pareja Q baja mucho la segunda y la tercera, y casi nada la primera.

**Paso 3. Los leptones de la 17.** Bajan sobre todo lo que ya estaba bajo. Si son ligeros, empeoran el hueco. Si pesan, lo dejan como estaba: 23,6, 31,8 y 30,7. Hacerlos pesados quita un problema, pero no arregla el otro.

**Paso 4. Dónde están el octeto y el triplete.** La cuerda nace con dos copias del color. Un campo las funde en una, y al hacerlo un bosón pesado se come un octeto. Queda, por tanto, uno menos de los que nacen:

| Cuerda | Octetos que quedan | Tripletes que quedan | Paridad del protón |
|---|---:|---:|---|
| 17 | 0 | 0 | sí |
| 1 | 1 | 0 | no con cuatro valores |
| 0 | 1 | 1 | **sí** |
| 24 | 2 | 2 | no |

La paridad no cambia estos números. Por eso ninguna de las 72 de la 17 la salva.

**Paso 5. La cuerda 0.** Sus mejores puntos con paridad dejaban ligeras, entre otras, una pareja Q, una d y una L. Lo veíamos como un defecto. Con el octeto y el triplete es casi lo que hace falta: con las tres a 10¹³ GeV las fuerzas pueden llegar a 24,1, 24,1 y 24,1. Aviso: esas masas las he puesto a mano. Falta ver si la cuerda las da.

## 1. Qué masa haría falta, a mano

Punto guardado de la cuerda 17 (paridad 1647693), supercompañeros a 10⁸ GeV, el resto de masas como están (`numerical`, dos lazos).

| Masa de las seis L y la e | 1/α₁, 1/α₂, 1/α₃ en la cuerda | Separación |
|---|---|---|
| 10⁸ GeV | 6,0, 9,8, 30,8 | 24,8 |
| 10¹² | 13,5, 19,1, 30,8 | 17,3 |
| 10¹⁴ | 17,1, 23,7, 30,8 | 13,7 |
| 10¹⁶ | 20,7, 28,2, 30,8 | 10,1 |
| 4·10¹⁷ (la cuerda) | 23,6, 31,8, 30,7 | 8,2 |

**No hay ninguna masa que baste.** Se pedía una separación de uno.

- *Con las dos Q movidas a mano.* Con las dos a 3·10¹³ GeV y los leptones en la cuerda, la separación mínima es 2,0. Con los leptones a 10¹⁶, 5,4.
- *Con Q y d movidas.* A un lazo, la salida más barata suma 7,5 factores de diez entre las parejas Q y 10,6 entre las d, sin ningún leptón ligero. Coste 16,5, justo fuera de lo que admite un SU(3) oculto (6 a 16) y por debajo de SU(2) (25 a 31).
- *Coste del punto* (parte 448): lo pesado, 10,4; los leptones a 10⁸ GeV añaden 39.

## 2. Los productos más cortos, por cargas

Con los 65 estados encendidos del punto y las reglas de cargas, momento y copias (`numerical`):

| Valores | Productos para las L ligeras | Para la e | Parejas que podrían pesar |
|---|---:|---:|---|
| 1 a 4 | 0 | 0 | ninguna |
| 5 | 4 | 0 | una |
| 6 | 0 | 0 | una |
| 7 | 628 | 24 | todas |
| 8 | 422 | 0 | todas |

Así que las cargas **no** los prohíben: sus masas son posibles por debajo de nueve valores. Pero hay dos avisos.

- *También pesaría el Higgs.* Su pareja está en el mismo bloque. Mantenerlo ligero pide otra condición, elegida.
- *Son pequeñas.* Con el crecimiento de cuatro campos (3,16 por valor) y sin ceros, las L quedan entre 10¹³ y 10¹⁵ GeV y la e a 10¹² GeV (`heuristic`). Las fuerzas darían 15,9, 23,2 y 30,8: separación 15. La regla de M65 divide además por n!, y las haría menores.

## 3. ¿Se aplica la regla de build-allorders?

*Solo en parte.* La cuerda 17 tiene los mismos campos t, girados un tercio en los tres planos, y los mismos U sin girar de un plano. La regla cubre choques de tres t con cualquier número de U. Tiene además w, wt y wtt, que giran dos planos y dejan uno quieto. Para esos no hay regla.

| Productos | Cuántos | Cubiertos |
|---|---:|---:|
| Seis campos de W, los seis encendidos | 30 | 30 |
| Seis campos, al menos cinco encendidos | 1444 | 814 |
| Masas de las L ligeras (5 y 7 valores) | 632 | 50 |
| Masa de la e ligera (7 valores) | 24 | 0 |

De los 30 primeros, 22 son de seis U. En M65 los de seis U valen cero siempre. Si pasa lo mismo aquí, que es lo esperable porque los U son del mismo tipo, solo quedan ocho (`heuristic`). El sorteo los trataba como distintos de cero, así que el punto guardado se movería.

**Me paro aquí**, como pide el encargo. El paso 1 ya decide y los coeficientes no lo cambian: aunque todos fueran grandes, las fuerzas no se encuentran. No he calculado los 632 ni he vuelto a resolver el punto.

## 4. La cuerda 0, a mano

Una pareja Q, una d y una L a la misma masa, un octeto y un triplete. En cada fila las masas del octeto y del triplete están elegidas para acercar las fuerzas, en pasos de diez (`numerical`; masas **elegidas**).

| Q = d = L | Octeto | Triplete | 1/α₁, 1/α₂, 1/α₃ | Separación | Coste |
|---|---|---|---|---:|---:|
| 10¹¹ GeV | 10¹³ | 10¹⁷ | 23,2, 21,7, 21,8 | 1,4 | 16,7 |
| 10¹² | 10¹³ | 10¹⁷ | 23,6, 23,3, 22,9 | 0,7 | 14,2 |
| 10¹³ | 10¹³ | 10¹⁶ | 24,1, 24,1, 24,1 | 0,1 | 11,7 |
| 10¹⁴ | 10¹² | 10¹⁴ | 24,6, 24,1, 24,1 | 0,5 | 9,2 |
| 10¹⁵ | 10¹² | 10¹³ | 25,0, 24,9, 25,2 | 0,4 | 6,7 |

De 10¹² a 10¹⁵ GeV el coste cae dentro de lo que admite un SU(3) oculto. Los puntos vistos en la 0 dejan además una o más L, o una fuerza extra, según la paridad: 3436275 y 3492436 son las dos más limpias.

## 5. La cuerda 24, en una línea

Los ceros calculados pueden devolverle el vacío, pero no el protón: u d d y Q d L son choques de tres campos y valen ±1.

## Límites

- Punto único de la 17. Que falten octeto y triplete vale para toda la cuerda; las cifras de separación, para ese punto.
- La salida con Q y d está hecha a un lazo y no se ha buscado en las ecuaciones.
- «Podrían pesar» es una cota por cargas, con números libres. En M65 más de la mitad de los productos permitidos valen cero.
- Supercompañeros a una sola masa. Sin umbrales de la cuerda, que podrían mover una o dos unidades, no ocho.
- El uso de la regla de seis U fuera de M65 no está comprobado.
- En la cuerda 0 los coeficientes de cuatro y seis campos eran sorteados.

## Títulos propuestos

- **R17602** (`numerical`) At the stored point of string 17 no mass of its six light L pairs and e pair makes the three forces meet within one unit; the least spread is 8.2.
- **R17603** (`numerical`) After the fields that fuse the two copies are eaten, strings 17, 1, 0 and 24 keep 0, 1, 1, 2 colour octets and 0, 0, 1, 2 weak triplets; no parity changes this.
- **R17604** (`numerical`, one loop, masses chosen) Without octet or triplet the cheapest content that joins the forces costs 16.5, all in Q and d pairs.
- **R17605** (`numerical`, charges only) The light leptons of string 17 have no mass product up to four values; charges allow one pair at five and all of them at seven.
- **R17606** (`numerical`) The t t t U^n rule covers 50 of the 632 L products and none of the 24 e products.
- **R17607** (`numerical`, masses chosen) One Q, d and L pair between 1e12 and 1e15 GeV with one octet and one triplet join the forces within one unit at cost 7 to 14.

R17608 a R17610 y R17880 a R17889 quedan libres.

## Siguiente paso exacto

La cuerda 0 con las paridades 3436275 y 3492436: pedir en `build_light.py climb` que la única fuerza extra desaparezca y que solo queden sin masa una Q, una d, una L y el Higgs. Después, contar a mano qué producto de cinco o siete valores da masa a esa pareja Q, porque de ella depende todo. Decide si hay una cuerda con el protón a salvo y las fuerzas juntas.
