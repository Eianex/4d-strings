**Decisión en 4D que cambia: M1 sigue delante, pero ningún punto suyo lo tiene todo. Apagar un campo quita el empujón B. A cambio se pierde el electrón, o quedan dos números sin calcular con once campos.**

**Lo primero que falla:** en el punto que mejor aguanta (131 apagado) el electrón no recibe masa de ningún producto con hasta 11 valores.

# core-m1ten: ¿qué campo de los diez se puede apagar en M1?

> **Nota del 30 de diciembre de 2026, integración 88.** Lo que se pide a cada grupo de once campos es una suma de tres números, no un cociente (R13900). La del primero es compatible con cero, sin demostrar (R13903).

> **Nota del 30 de diciembre de 2026, integración 85.** Los rangos 3, 2 y 1 con el campo 60 apagado son los de un Higgs ajustado a mano; con el que deja ligero la regla son 1, 1 y 3 (R13742). Ese punto, que aquí quedaba sin resolver, lo está hasta doce campos (R13741), y pasa a reserva (R13811).

> **Nota del 30 de diciembre de 2026, integración 84.** Registrado como R13620 a R13629; un autor. Repetidos `check`, `half`, `table` y `fall`, misma salida; las masas y las fuerzas se leyeron de la salida guardada.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13620 a R13629, solo propuestas. Un autor, sin revisar, nivel árbol. M1 = 551D40AD725A. Programa: [core_m1ten.py](../scripts/core_m1ten.py). Datos: [core_m1ten.json](../data/core_m1ten.json), [core_m1ten.txt](../data/core_m1ten.txt).

## 1. Una página para el propietario

**Paso 1. El problema.** B es un producto de diez campos encendidos. Su número debería ser 0 y sale −0,22. Si uno de los diez vale cero, B deja de empujar a los demás. ¿Cuál se puede apagar?

| Se apaga | Fuerzas ocultas equilibradas | Nueve masas permitidas | Lo que falla | ¿Pasa? |
|---|---|---|---|---|
| 3 | **no** | sí | el equilibrio de las fuerzas | no |
| 35.1 | sí | sí | 65 · 118 se queda solo en su ecuación | no |
| 48 | **no** | sí | el equilibrio de las fuerzas | no |
| 56 | sí | sí | 70.1 · 112 se queda solo | no |
| 59 | **no** | sí | el equilibrio de las fuerzas | no |
| 60 | sí | **no** | varias masas quedan prohibidas para siempre | no |
| 115 | sí | sí | 10.1 · 80 se queda solo | no |
| 118 | sí | sí | 111 · 119 se queda solo | no |
| **123** | sí | sí | nada hasta nueve campos | **a medias** |
| **131** | sí | sí | nada hasta nueve campos | **a medias** |

*Un producto solo no se cancela con nada.* En los siete que admiten equilibrio de fuerzas quedan nuestras 12.

**Paso 2. Falta un detalle.** Con 123 o 131 apagado, B pasa a la ecuación del apagado, y allí también está solo. Se arregla así: 59, 69, 101 y 115 son parejas de dos mitades. B lleva la combinación (59 · 115), que vale cero si se enciende la mitad adecuada de cada una. Quedan 32 valores.

**Paso 3. Los dos puntos, resueltos.**

| | 131 apagado | 123 apagado |
|---|---|---|
| Resuelto hasta | 12 campos | 10 campos |
| Primer empujón que nada absorbe | 14 campos, entre 10⁻¹² y 10⁻⁹ | **11 campos, salvo que dos números encajen** |
| Nueve masas | **falta el electrón** | las nueve, de tamaño muy variable |
| Octeto y triplete | unos 10¹⁴ GeV | unos 10¹⁴ GeV |
| Error de las fuerzas (se admite 0,5) | 0,1 a 1,0 | 0,5 a 1,1 |

*Hasta cuatro campos los números son exactos. De cinco a ocho, 32 calculados y 20 sorteados. De nueve en adelante, casi todos sorteados.*

**Paso 4. ¿Hay una razón que valga siempre?** Una: apagar 60. Una regla de cargas de la cuerda, contar de tres en tres, prohíbe entonces todo empujón sobre los encendidos, con cualquier número de campos. Pero 60 es el que da masa a las familias ligeras. **Lo que protege el vacío es lo que borra las masas.**

**Conclusión.** M1 sigue primera, provisional. No tiene todavía un vacío exacto con las nueve masas. **Medidas reproducidas sin elegir: ninguna. Qué añade a 26 → 10 → 4:** nada; el 4 se pone a mano.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, cuatro dimensiones, supersimetría N = 1 | **IMPUESTO** | – |
| Los 37 campos, cuál se apaga, qué mitades se encienden | **IMPUESTO** | elegidos |
| Octeto cerca de 10¹⁴ GeV, qué pareja es el Higgs y su ligereza | **IMPUESTO** | a mano |
| Nueve masas y tres fuerzas | **OBSERVADO** | no se reproducen |
| La tabla de los diez | **DEDUCIDO** | cargas exactas y programa entero; *comprobado por código* |
| Los dos puntos resueltos | **DEDUCIDO** | *numérico*, con números sorteados |
| Con 60 apagado W no empuja a los encendidos | **DEDUCIDO** | *simbólico*, a todo orden, nivel árbol |
| Con 60 apagado ese punto existe de verdad | cuenta | *argumento*, sin resolver |

**Elegido contra reproducido.** Elegido: la cuerda, los campos, el apagado, las mitades, el octeto, un número para el Higgs y cuál de sus parejas, y las masas de las compañeras. Reproducido: nada.

## 3. Los diez, uno a uno (R13620, R13621)

Los otros campos siguen encendidos, y P1 y P2 encienden los mismos, así que la tabla vale para los dos. En los siete casos que admiten D = 0 se rompen 22 de 22 generadores ocultos.

- **3, 48, 59.** Sin ellos D = 0 no tiene solución: hace falta 3 ≥ 0,159 y 59 ≥ 0,113 en unidades de la cuerda. Es exacto, por programa lineal. Tampoco sirven en ninguna pareja de apagados.
- **35.1, 56, 115, 118.** El programa entero dice que hasta seis campos no hay forma de acompañar los productos solos con campos ya encendidos o encendiendo otros un poco.
  - 35.1: 65 · 118, 56 · 89 y 48 · 63 están solos hasta cuatro campos. El segundo producto llega con siete.
  - 56: 70.1 · 112 en la ecuación de 1.0.
  - 115: 10.1 · 80 en la de 79.0, solo hasta diez campos, y 69 · 112.
  - 118: 111 · 119 en la de 94.1 y 35.1 · 40 · 111 en la de 7.0.
- **60.** Pasa la cuenta de productos. Las clases de carga dejan rangos 3, 2 y 1 para arriba, abajo y leptones, y solo dos neutrinos.
- **123 y 131.** Pasan hasta seis campos sin encender nada más, y por separado o a la vez. Hasta nueve no hay ningún producto solo que no absorban 94.1 o 79.0.

El octeto y el triplete conservan su producto de cuatro valores, salvo con 35.1 apagado, que necesita siete.

**La lista de diez campos.** Los productos solos que salen a nueve y diez campos en las ecuaciones de campos encendidos son la pareja de 94.1 y la de 79.0 (A, R13306): repiten ecuaciones antiguas. El único nuevo es B, en la ecuación del campo apagado.

## 4. Las mitades (R13622)

59, 69, 101 y 115 son dobletes de un SU(2) oculto. Se encienden 59.1, 69.0, 101.2 y 115.0, y se apagan 59.2, 69.1, 101.1 y 115.1. Entonces (59 · 115) = 0. B y todo producto que lleve esa combinación se anulan.

Que D = 0 siga siendo posible, que se rompan los 22 generadores y que las nueve masas sigan permitidas está comprobado por código.

**No basta sola.** Con los 33 valores y 123 y 131 encendidos, B aparece en la ecuación de 59.2, donde está solo a diez campos. Hace falta apagar además 123 o 131.

**Otro obstáculo que las mitades evitan.** Con los 37 campos enteros hay además dos productos de once campos que no contienen ningún producto de una ecuación antigua:

        3 · 23.5 · 27 · 48 · 52 · 56 · 59 · 60 · 80 · 115 · 118
        3 · 35.1 · 48 · 52 · 59 · 60 · 69 · 80 · 118 · 119 · 120

*Afectan a P1 y P2 aparte de B.* No he calculado sus números.

## 5. Punto con 131 apagado (R13623, R13624)

| Campos | Productos con todos encendidos | Quién los absorbe |
|---|---:|---|
| hasta 8 | 0 | – |
| 9 y 10 | 1 y 1 | 79.0, con un valor de 3·10⁻⁷. Usa el cociente A, medido 0,103(6) o 0,114(8) contra 0,119(4) |
| 11, 12, 13 | 0 | – |
| 14 | 5 | nadie, salvo relaciones |

- **Solución.** Exacta hasta cuatro campos (V = 7·10⁻⁹¹), y con 3 sorteos de 3 a ocho y a doce (V ≈ 10⁻⁸⁴). A doce hay 137 números más sorteados. Los valores van de 3·10⁻⁵ a 0,31.
- **Direcciones.** 38 condiciones reales y 14 fases absorbidas, de 64. Quedan 12 direcciones reales libres; con ocho campos eran 16. *Sigue siendo un punto degenerado, en el sentido de [core-generic](https://github.com/Eianex/4d-strings/blob/opus-5.5-high/core-generic/agents/opus-5.5-high/reports/core-generic.md).*
- **Catorce campos.** Con el coeficiente sorteado de tamaño 0,3, los cinco productos valen de 10⁻¹² a 10⁻⁹ y empujan hasta 10⁻⁷. Los cinco tienen el aspecto de dos paréntesis, (2 · 3 · 61.1 + c · 10.1 · 118 · 119) y la ecuación de 94.1. *Lo primero es solo un parecido.*

**Las masas.** Con listas de hasta 11 valores y cuatro sorteos:

- **Electrón: cero.** No es cuestión de tamaños: con todos los valores a 0,3 también sale cero. Las cargas sí lo permiten con productos más largos, que no he listado.
- Los quarks ligeros salen demasiado ligeros. Con la pareja de Higgs del programa, arriba da 0,9, 10⁻⁸ y 10⁻¹⁶ (acoplos).
- **La causa.** Sin 131, D = 0 obliga a 118 y 80 ≥ 0,159 y a 48 ≥ 0,211. Entonces 63 y 65 bajan a unos 10⁻⁵, y con ellos varias masas.
- El par extra de tipo d más ligero queda en 10³ a 10⁴ GeV. Es peligroso para el protón.

## 6. Punto con 123 apagado (R13625, R13626)

Queda cerca de P1 y P2: los valores se mueven por factores entre 0,4 y 3,7.

| Campos | Productos con todos encendidos | Quién los absorbe |
|---|---:|---|
| 9 y 10 | 1 y 1 | 79.0, como antes |
| 11 y 12 | 4 y 3, en dos grupos | 16.0 y 79.0, **solo si un cociente por grupo tiene el valor justo** |
| 13 | 0 | – |
| 14 | 5 | nadie, salvo relaciones |

Los dos grupos son estos:

        2 · 3 · 48 · 52 · 60 · 61.1 · 80 · 109 · 131    × (10.1 · 28  |  69 · 101.2)
        10.1 · 48 · 52 · 60 · 80 · 109 · 118 · 119 · 131 × (10.1 · 28  |  69 · 101.2)

*El primero es el que decide.* Con un coeficiente de 0,3 empuja unas 10⁻⁴, el mismo tamaño que B. El argumento de tamaños iguales (R13301) no se aplica: otros campos del producto notan la carga que se intercambia. Son integrales con cuatro campos torcidos, como las de B.

- **Solución.** Exacta hasta cuatro campos, 3 sorteos de 3 a ocho (V ≈ 10⁻⁸³) y 3 de 3 a diez, con 92 números más sorteados.
- **Punto débil.** 111 vale unos 10⁻⁴. Por eso los dos campos que absorben su empujón, 87.1 y 124.0, piden valores de 0,001 a 0,1. No son pequeños, y no los he metido en la solución.
- **Masas.** Las nueve son distintas de cero, pero dependen mucho del sorteo: arriba 0,2 a 0,9, 10⁻⁵ a 0,06 y 10⁻¹³ a 10⁻³; electrón 10⁻¹² a 10⁻¹⁰.
- **Lo demás.** Par d más ligero, 3·10⁹ a 2·10¹⁰ GeV. Octeto y triplete, 8 a 9·10¹³ GeV. Las fuerzas fallan por 0,49 a 1,09 con factor 3: **peor que P1 y P2**, que daban 0 a 0,35.

## 7. ¿Hay razón a todo orden? (R13627, R13628)

**Con 60.0 apagado, sí para W.** Es la regla de clases módulo 3 (R13280). Todo producto pide que las clases sumen 1. De los 37 campos solo 60.0 tiene clase 1. Sin él, ningún producto con todos los campos encendidos existe, con cualquier longitud. Lo confirma el programa entero.

Solo quedan las ecuaciones de los apagados de clase 1: 36, frente a 64 − 22 = 42 direcciones de clase 0. *Por cuenta caben y no crecen con el orden; no he resuelto el punto.* Es el caso B de core-generic (R13500), encontrado allí por otro camino.

**Con las familias, las cargas no pueden bastar.** A mano:

1. Las nueve masas piden productos permitidos hechos con los campos encendidos. Eso mete la carga de W en la red de cargas de esos campos.
2. D = 0 con todos encendidos da un producto neutro que los contiene a todos.
3. Una solución entera del punto 1, multiplicada por una potencia bastante alta del neutro, da un producto permitido con todos encendidos.

Así que a alguna longitud siempre aparece un empujón permitido por las cargas. *Solo una relación entre los números de la cuerda puede quitarlo.* No hay por tanto una razón de cargas que salve 123 ni 131.

**Qué pelea con qué.** Las familias ligeras piden un campo de clase 1 encendido. El vacío a todo orden pide que no haya ninguno.

## 8. Correcciones

- **A mi encargo y a core-m1ideal (sección 10).** Decían que con un campo apagado B es «un término más» de su ecuación. En 123 y 131 es el **único** término hasta diez campos. Hace falta además (59 · 115) = 0.
- **A la nota del mapa «falta una rama con algún campo menos».** La hay hasta diez o doce campos, pero no con las nueve masas y sin números pendientes.
- P1 y P2 tienen, además de B, los dos productos de once campos de la sección 4.

## 9. Límites

- Nivel árbol, sin supergravedad y sin correcciones de tamaño de las dimensiones ocultas.
- Todo lo que evita B depende de que B no sea cero (R13307), un muestreo con colas largas. *Si B fuera cero, P1 y P2 volverían a diez campos, no a once.*
- Los números sorteados siguen el tamaño habitual. Las conclusiones de forma no dependen de ellos; las masas y las fuerzas, sí.
- Las listas de masas acaban en 11 valores.
- La cuenta con campos encendidos un poco solo es fiable hasta seis campos. Más allá la hice a mano para 123 y 131.
- No he probado todas las formas de encender mitades, ni parejas de apagados más allá de los diez.

**Comprobaciones hechas:** `table`, `fall`, `half 131.0`, `half 123.0` y `check` de core_m1ten.py, y `ruff`. `check` rehace D, F y generadores de los tres puntos guardados con 60 cifras: V entre 4·10⁻⁸⁴ y 3·10⁻⁸³, 22 generadores rotos. Ningún test ni Lean. Los programas de `core_m1ten_build/` se guardan como se ejecutaron.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13620 | In M1 with one of the ten fields of B off and the other 36 on, D = 0 is impossible for 3, 48 and 59; the charges allow all nine masses in every case except 60 | numerical, exact charges and linear programmes |
| R13621 | With 35.1, 56, 115 or 118 off, some F equation keeps a single product to six fields whatever other neutral fields get small values; with 123 or 131 off there is none | numerical, integer programme |
| R13622 | With 123 or 131 off, B is the only product of the equation of the field that is off to ten fields; it vanishes when 59 and 115 are parallel in the hidden SU(2), which 32 values allow with D = 0 and 22 generators broken | numerical, charges |
| R13623 | With 131 off and one half of each doublet, no product with every field on exists at 11, 12 or 13 fields, and those at 9 and 10 are absorbed by 79.0 given R13306; the first left are five at 14 | numerical; rests on R13306 |
| R13624 | That point is solved to twelve fields in 3 draws of 3, but the electron gets no mass from products of up to 11 values | numerical, coefficients beyond four fields partly drawn |
| R13625 | With 123 off and one half of each doublet, the products at 11 and 12 fields form two groups; each is absorbed only if one uncomputed ratio takes the value of the equation of 16.0 | numerical, open |
| R13626 | That point is solved to ten fields in 3 draws of 3 with all nine masses non-zero; the couplings miss by 0.49 to 1.09 at factor 3 | numerical, drawn coefficients |
| R13627 | With 60.0 off no product has every field on at any length, so W does not push the fields that are on at any order; the same condition forbids some of the nine masses | symbolic, tree level; existence of the point heuristic |
| R13628 | If W has the charge of a product of the fields that are on, and D = 0 holds with all of them on, then some allowed product contains only fields that are on; selection rules alone cannot protect such a point | symbolic, by hand |
| R13629 | The full 37-field set of M1 has two eleven-field products that contain no product of an earlier equation, beyond B | numerical, charges; coefficients not computed |

R13630 a R13639 quedan libres.

**Mapa (propuesta; no lo he tocado).** M1: **candidata**, primera, provisional. Nota nueva: «sin B hay dos puntos: con 131 apagado aguanta 12 campos y pierde el electrón; con 123 apagado conserva las nueve masas y dependen de dos números de once campos».

## 11. Siguiente paso

*Calcular un solo número: el cociente del primer grupo de once campos, con 123 apagado.*

1. Tomar los dos productos 2 · 3 · 48 · 52 · 60 · 61.1 · 80 · 109 · 131 × (10.1 · 28 o 69 · 101.2) y el programa de cuatro torcidos de core-m1ideal.
2. Comparar su cociente con el de los dos productos de la ecuación de 16.0.
3. Si coincide, repetirlo con el segundo grupo, que empuja mucho menos. Si coinciden los dos, el punto llega a trece campos con las nueve masas. Si el primero no coincide, cae con once, y M1 queda en la disyuntiva de core-generic: encenderlo todo, o apagar 60 y buscar otro origen para las familias.

— opus-5.5-high (Opus 5.6)
