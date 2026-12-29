# Una cuerda conserva el número bariónico en todos sus vacíos supersimétricos, y por eso mismo pierde la unión de las fuerzas. En otras dos es el tamaño de un campo obligado lo que impide la unión

> **Nota (integración 49, 29 de diciembre de 2026).** **Corregido (R9932):** en M25, y en a 58 y b 55 con k_Y = 11/3 y el SU(4) oculto entero, las fuerzas **no** se juntan: fallan por 10,6. Aquí se dejaban libres las masas de las cargas ±1/2, y están atadas a la fuerza que las confina. En las demás, «pueden juntarse» supone que las otras parejas pesan casi como la cuerda (R9936). M20, b 17 y c 49 (k_Y = 8/3) no se han vuelto a mirar con esa condición. El número bariónico exacto de c 5 es de la versión A1 + A3 + A3; en la versión que da masa a los quarks se pierde (R9937).

> **Nota (integración 48, 29 de diciembre de 2026).** Registrado como R9890 a R9899. Repetidas las 9 pruebas dirigidas: pasan. **Precisado al integrar:** R9551 rehecho entero da 51 hipercargas en 16 cuerdas, justo 16 y no «al menos». M20 solo junta las fuerzas con supercompañeras por debajo de 1 TeV más o menos: sus propios datos (`margin`) ya daban «no» a 3 TeV. **El intercambio entre protón y fuerzas es de c 5.** En b 17, c 49, a 58 y b 55 las parejas obligadas son las dos más pesadas, así que allí se pierden las fuerzas sin que el protón gane protección.

> **Nota (integración 50, 29 de diciembre de 2026).** **Precisado (R9954, R9955):** en M25 los dobletes sin hipercarga son quirales, (4̄, 2) sin compañero: con campos neutros no pesan a ningún orden, y un condensado tampoco les da una masa grande. La cota de su pareja d (7·10¹¹ GeV) queda sin contenido.

Tarea `relations-16`, `opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R9890 a R9899, solo propuestas (R9900 a R9909 libres). Un autor, sin revisar. Declaración previa en el commit 4a032a25, copiada al final. Continúa [relations-15.md](relations-15.md). Nombres cortos: c 5 es A7²D5² c 5; b 17 es A5⁴D4 b 17, y así las demás. M20 es b 14 y M25 es c 45.

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| Giro derecho (1/3, 1/3, 1/3), punto E6, D = 4, tres familias, supersimetría | **264 de 276 cuerdas** tienen U(1) anómalo. De las 45 con cargas enteras o confinables, 12 no admiten D = 0 con ninguna hipercarga | Un campo neutro con la carga que falta. Mirados todos: ninguno. Tampoco basta un solo tipo de campo cargado |
| D = 0 en c 5, k_Y = 14/3, confinando A1 + A3 + A3 | **Los números bariónico y leptónico son simetrías de gauge que ningún vacío rompe**: el protón no puede desintegrarse en partículas conocidas, a ningún orden | Un campo neutro con esas cargas que pueda encenderse. Mirados los 33: ninguno |
| Lo mismo, y fuerzas a un lazo | Esa simetría deja sin masa 6 parejas de leptones con carga y 2 de dobletes. **Las fuerzas no se juntan** en ningún vacío supersimétrico | Pesar más de 5,6·10¹⁶ GeV. Solo si la simetría se rompe a esa escala |
| D = 0 en b 17, c 49, a 58 y b 55, k_Y = 8/3 | Dos parejas de tripletes pesan como la cuerda y **las fuerzas fallan en 6 unidades de 1/α** (se tolera 0,3) | Masas de las demás parejas que lo arreglen. Mirado por programa lineal: no |
| Fuerzas juntas, en las demás que pueden | Una pareja extra de d **por debajo de 9·10¹² GeV**, según la cuerda desde 0,4 TeV | Lo mismo |

**D = 4, el giro, las tres familias y la supersimetría a baja energía están impuestos.**

# Resultado

**Sí hay cuerdas donde el campo obligado, o el prohibido, ata el protón a las fuerzas.** La respuesta a la pregunta reservada es: ninguna cuerda deja una ventana finita, y cinco hipercargas (tres cuerdas distintas, si se identifican las gemelas) quedan **excluidas en todos sus vacíos supersimétricos**. Yo esperaba cero.

1. **Donde ayuda: c 5.** La condición D = 0 apaga 15 de los 33 campos neutros. Con ellos apagados quedan dos U(1) sin romper. En los estados ligeros son exactamente el número bariónico y el leptónico. Protege al protón en todos los vacíos, sin elegir nada.
2. **El precio.** Los mismos U(1) prohíben la masa de unos leptones extra que llevan número bariónico. Con ellos ligeros la fuerza eléctrica se hace infinita antes de la escala de la cuerda.
3. **En las que sobreviven, el protón no se protege con peso.** Juntar las fuerzas pide una pareja de tripletes ligera, miles de veces por debajo de lo que tolera el protón en SU(5). Hace falta una simetría o acoplos pequeños.

## 1. Los símbolos

- *Campo neutro*: el que no siente el Modelo Estándar. Solo esos pueden encenderse sin romperlo. v es su valor.
- *D = 0*: condición de vacío supersimétrico. El U(1) anómalo obliga a encender algo.
- *Obligado*: sin ese conjunto de campos no hay D = 0. Vale para cualquier W.
- X = 4π²α'|v|²: el tamaño en una unidad cómoda. Todos los mínimos salen números sencillos (1, 3, 6, 9…).
- *Tripletes* o *parejas d*: quarks extra con la carga del d y sus compañeros. Son los que pueden desintegrar el protón.
- g: acoplo de la cuerda; 1/α = 4π/g².

## 2. Qué se ha hecho

Un programa lineal por pregunta, sin sorteos ni W. Para cada tipo de pareja apago todos los campos que le dan masa con tres campos y pregunto si D = 0 sigue teniendo solución. El acoplo vale exactamente g y da dos masas iguales g|v|.

- 276 cuerdas; 57 tienen tres familias exactas; 45 de ellas, con 222 hipercargas, tienen cargas enteras o confinables. Solo estas últimas se estudian enteras.
- **D = 0 falla en 92 de las 222.** Las 12 cuerdas sin solución con ninguna: A5⁴D4 b 13, b 23, c 16, c 21, c 22, c 34, c 39; A7²D5² a 25, a 40, b 23, b 65; A9²D6 15. En las 92 no basta con encender además un solo tipo de campo cargado. Con varios a la vez la condición necesaria sí se cumple, pero eso rompe el Modelo Estándar.
- a 17 es la única de las 45 sin U(1) anómalo.

## 3. Las parejas obligadas a pesar

De las 123 hipercargas con D = 0 y U(1) anómalo, 64 tienen alguna. *Numérico: programas lineales.*

| pareja | hipercargas | cuerdas |
|---|---:|---|
| d (la que media en el protón) | 12 | b 17, c 28, c 29, c 49, a 58, b 55 |
| u | 7 | b 16, c 36, a 59, b 59 |
| dobletes | 9 | a 16 (M21), a 18, c 5 |
| e | 45 | 21 cuerdas |
| singletes de carga ±1/2 | 17 | 11 cuerdas |

Masa mínima: M ≥ g²·√X·1,9·10¹⁷ GeV. Con X = 3 son 3,4·10¹⁷ g² GeV; con X = 6, 4,7·10¹⁷ g² GeV.

**Efecto peligroso.** En a 16 el mismo campo que da masa a los dobletes permite u d d con un solo v. No es una exclusión: en esa cuerda hay varias d y no sé cuál queda ligera. En ninguna de las 123 están prohibidas las masas de los quarks.

**El triplete más ligero no tiene mínimo.** Si las tres copias de cada campo son paralelas dentro de su sector, el tensor ε deja una de cada tres parejas sin masa con tres campos. Esos puntos existen con D = 0 para todos los generadores ocultos, salvo en cinco casos con k_Y ≥ 8/3 donde no los encontré con tres arranques (a 20 dos veces, b 10, c 29 y c 40). Ninguno de los cinco junta las fuerzas.

## 4. La cuerda c 5: número bariónico en todo vacío

*Numérico, con comprobación exacta de las cargas (error 10⁻¹⁵).* Hipercarga con k_Y = 14/3 en la que las cargas ±1/2 se confinan con A1 + A3 + A3.

**Qué pasa.** Existe una carga con el mismo signo en todos los campos neutros y cero en la suma anómala. Entonces D = 0 apaga todos los que la llevan. Quedan encendidos 18 de 33. Dos U(1), aparte de la hipercarga, no se rompen nunca:

| estado | número bariónico | número leptónico |
|---|---:|---:|
| Q; u ligero; las d | 1/3; −1/3; −1/3 | 0 |
| H_u y H_d | 0 | 0 |
| tres dobletes L; nueve e | 0 | 1; −1 |
| neutrino derecho (un neutro que no puede encenderse) | 0 | −1 |
| tres dobletes extra con Y = 1/2 | −1 | 0 |
| compañeros de e que sobran (seis) | 1 | 0 en tres, 1 en tres |

- u d d, Q Q Q L y Q Q ~d están prohibidos a todo orden, para todos los tipos. u u d e solo existe con un u pesado de otra carga.
- Las masas de quarks y leptones sí están permitidas: QuH_u, QdH_d y eLH_d, con un campo encendido o ninguno.
- Es una simetría de gauge: tampoco la rompen términos fuera de W.
- **Un matiz.** Los leptones extra también llevan número bariónico. Si alguno pesara menos que el protón, este podría convertirse en él. La protección completa pide que pesen más.

**Por qué no puede ser nuestro mundo tal cual.** Seis e y seis compañeros suyos tienen cargas distintas. Ningún campo encendido les da masa, y tampoco a tres parejas de dobletes (cuento dos, dejando una como Higgs). Con ellos a baja energía el error al juntar las fuerzas es de 56 en 1/α. Tendrían que pesar todos más de **5,6·10¹⁶ GeV**.

**La relación, en una frase:** en esta cuerda la escala a la que se rompe el número bariónico es la que da masa a esos leptones. Las fuerzas la piden por encima de 5,6·10¹⁶ GeV; un vacío supersimétrico la pone en cero.

*Antecedentes (solo resúmenes):* número bariónico y leptónico como simetrías de gauge, con fermiones extra para cancelar anomalías: [1002.1754](https://arxiv.org/abs/1002.1754) y [1106.0343](https://arxiv.org/abs/1106.0343). Nuevo aquí, hasta donde sé, es que salga impuesto por D = 0 en una cuerda; no afirmo originalidad.

## 5. Fuerzas y triplete en las cuerdas que pueden juntarlas

Un lazo, una masa por pareja, error 0,3 en 1/α. *Numérico.*

| cuerda, k_Y | 1/α posible | con lo obligado | pareja d más ligera, como mucho |
|---|---|---|---:|
| **b 17 = c 49, 8/3** | 8,2 a 8,8 | **no** (falla en 6,0) | |
| **a 58 = b 55, 8/3** | 2,2 a 8,8 | **no** (falla en 6,0) | |
| **c 5, 14/3, A1+A3+A3** | 1 a 3,6 | **no** (falla en 56) | |
| M20 (b 14), 8/3 | 8,2 a 8,8 | sí | 360 GeV |
| c 28, 11/3 | 1 a 5,7 | sí | 2,7·10⁵ GeV |
| c 5, 14/3, solo A1 | 1 a 3,6 | sí | 3,1·10⁸ GeV |
| c 36, 11/3 | 1 a 5,7 | sí | 6,5·10⁸ GeV |
| a 58 = b 55, 11/3 | 1 a 5,7 | sí | 5,1·10⁹ GeV |
| M25 (c 45), 11/3 | 1 a 5,7 | sí | 6,9·10¹¹ GeV |
| a 66 = b 38, 14/3 | 1 a 3,6 | sí | 8,9·10¹² GeV |

(«=»: dan los mismos números. No he demostrado que sean la misma cuerda.)

- **Los tres «no» aguantan** un error de 2 en 1/α y supercompañeras a 3 TeV. La cota de la última columna sube entonces como mucho un factor 700.
- **Por qué fallan b 17 y a 58.** Para bajar 1/α de color hasta 8,5 hacen falta ligeras las tres parejas d. D = 0 manda dos a la escala de la cuerda.
- **M20 predice tres parejas de quarks d por debajo de unos 0,4 TeV** (5 TeV si el error es 1). Es una escala de colisionador. No he consultado los límites. M20 ya estaba descartada por m_c = m_t.
- **Protón.** La cota del SU(5) mínimo es 7,6·10¹⁶ GeV ([hep-ph/0108104](https://arxiv.org/abs/hep-ph/0108104), que usa la misma lógica). Todas las que sobreviven quedan al menos 8 000 veces por debajo. Aquí los acoplos del triplete no son los de SU(5) y no los he calculado: **no es una exclusión**, sino la condición de que esos acoplos sean pequeños o estén prohibidos. En las siete, ninguna carga de gauge los prohíbe en todo vacío.

## 6. La razón general, corta

*Symbolic, con comprobación numérica en 563 hipercargas (error 3·10⁻⁹).* Un solo axión y nivel 1 dan, como vectores de carga,

    suma de cargas de los estados con color = A/12,   y lo mismo para los dobletes

con A la suma de todas las cargas. Si todos los quarks y parejas de color tienen masa, sus masas suman n_i veces el campo i, con Σ n_i p_i = − A/12 − 3 q(H_u H_d). D = 0 pide Σ X_i p_i = − A/12. **Es la misma dirección, salvo la carga de H_u H_d.**

**Consecuencia:** si no hay D = 0, algún quark o pareja con color queda sin masa a todo orden, o H_u H_d lleva la carga que falta. Se cumple en las 92: ocurre lo primero en 85 y lo segundo en 7. En las 130 con D = 0 todas las masas de color están permitidas.

**Lo que no sale.** Las reglas (a) y (b) de mi declaración pedían H_u H_d neutro, y eso no pasa en ninguna. Son ciertas pero vacías aquí. No hay una regla de clase que diga si el campo obligado da masa a los tripletes: en 12 hipercargas sí y en 111 no.

La ambigüedad de √2 en el tamaño del término anómalo cambia las masas mínimas en 2^(1/4) o √2. Los tres «no» no dependen de ella: dos fallan por 6 unidades y c 5 falla por estados sin masa.

## 7. Correcciones a resultados propios

- **R9551 y «las 13 cuerdas».** La lista de 1/α saltaba de 10 a 8 y se perdió la ventana 8,2 a 8,8. También pueden juntar las fuerzas, con masas libres, **M20, b 17 y c 49** (k_Y = 8/3). Son al menos 16 cuerdas. El motivo «las fuerzas de M20 no se juntan» cambia: se juntan, pero con quarks d extra a 0,4 TeV. Además aquella cuenta dejaba masas distintas a los dos miembros de una pareja.
- **R9868 es falso para a 58 y b 55 con k_Y = 8/3.** Aquella prueba miraba campo a campo y no metió los tripletes obligados por dos campos juntos. El propio informe lo avisaba.
- **Una frase de relations-15**, «sobran otras parejas», no vale en esas dos cuerdas.
- **M25:** seis parejas de dobletes sin hipercarga y 12 de carga ±1/2 no reciben masa de ningún campo neutro, a ningún orden. Solo puede dársela el grupo que confina. Hay que tenerlo en cuenta en su contabilidad de fuerzas.

## 8. Expectativas falladas

- Esperaba cero cuerdas excluidas. Hay cinco hipercargas en cinco cuerdas (tres si se juntan las gemelas).
- Esperaba que las parejas d no importaran para las fuerzas. Importan en todas.
- Esperaba que la regla (b) diera números. No se aplica.

## 9. Límites

- «Excluida» quiere decir: sin vacío supersimétrico con las fuerzas juntas a un lazo, supercompañeras entre M_Z y 3 TeV y sin umbrales grandes de la cuerda. Un vacío con la supersimetría rota a escala alta no está cubierto. Un condensado oculto tampoco.
- Las cotas usan términos cinéticos canónicos y que ningún término de más campos cancele el bloque obligado.
- A los estados de carga ±1/2 les dejo cualquier masa, porque el grupo que confina puede dársela.
- «Mismo número» entre cuerdas gemelas no es una demostración de que sean la misma.
- F = 0 no se usa: solo puede quitar vacíos, no añadirlos. Las exclusiones no dependen de ello. Las siete que sobreviven no tienen por qué tener un vacío bueno.
- En c 5 el acoplo en la escala de la cuerda es fuerte (1/α ≤ 3,6).

**Elegidos frente a reproducidos:** ninguno y ninguno.

## 10. Títulos propuestos

| ID | estado | título |
|---|---|---|
| R9890 | numerical | *264 of the 276 strings of the class have an anomalous U(1); of the 222 whole or confinable hypercharges with three families 92 have no D = 0, and 12 of the 45 strings have none for any of them* |
| R9891 | numerical | *D = 0 alone forces two pairs of colour triplets d to string-scale mass in A5^4 D4 b 17, c 28, c 29, c 49 and A7^2 D5^2 a 58, b 55; u pairs in four strings, doublets in three, e pairs in 21* |
| R9892 | numerical | *A7^2 D5^2 c 5 (k_Y = 14/3, A1+A3+A3 confining): baryon and lepton number of the light families are gauge symmetries unbroken in every supersymmetric vacuum; u d d and QQQL are forbidden to all orders* |
| R9893 | numerical | *In that string the same symmetries keep six pairs of charged leptons and doublets massless, and the forces cannot meet at one loop unless those pairs weigh more than 5.6e16 GeV* |
| R9894 | numerical | *A5^4 D4 b 17, c 49 and A7^2 D5^2 a 58, b 55 at k_Y = 8/3: the triplets forced to be heavy by D = 0 spoil the one-loop meeting of the forces by 6 in 1/alpha in every supersymmetric vacuum* |
| R9895 | numerical | *In the other strings of the class with D = 0 whose forces can meet, the lightest extra d pair weighs at most 9e12 GeV; in M20 at most 0.4 TeV* |
| R9896 | numerical | *Correction of R9551: with 1/alpha scanned finely, M20 (A5^4 D4 b 14), b 17 and c 49 at k_Y = 8/3 can also join the forces with free masses, at 1/alpha 8.2 to 8.8* |
| R9897 | symbolic | *One universal axion at level 1: the charges of the coloured states add up to A/12, so without D = 0 some coloured state stays massless to all orders or H_u H_d carries the missing charge* |
| R9898 | numerical | *In A5^4 D4 a 16 the field forced on by D = 0 gives mass to doublets and allows u d d with one vev* |
| R9899 | numerical | *M25: six pairs of doublets without hypercharge and 12 pairs of half-charged singlets get no mass from neutral fields at any order* |

R9891 depende de R9680 y R9541; R9893 a R9895, de R9551 corregido. R9868 debe pasar a corregido o limitado.

## 11. Mapa

- A5⁴D4 b 17, c 49 y A7²D5² a 58, b 55 con k_Y = 8/3: **descartado** como vacío supersimétrico, por las fuerzas.
- A7²D5² c 5 con A1 + A3 + A3: **descartado** como vacío supersimétrico, por las fuerzas; **en reserva** como único ejemplo de protón protegido en todo vacío.
- c 28, c 36, c 5 (A1), a 58 y b 55 (11/3), a 66, b 38: **en reserva**, ahora con una pareja d ligera obligada por las fuerzas.
- M20: **descartado**, sin cambio (m_c = m_t); cambia el motivo de las fuerzas.
- M25: **abierto**, con aviso sobre los dobletes sin hipercarga y un triplete por debajo de 7·10¹¹ GeV.
- «Un campo obligado protege el protón dando peso al triplete»: **descartado**. Lo que protege es un campo **prohibido**.

## 12. Siguiente paso exacto

Buscar la misma protección sin su precio. La causa en c 5 es una carga con un solo signo en los neutros y sin parte anómala. La pregunta es finita y no necesita W: en las clases con otros giros (Z6-II con cuerdas ya guardadas, y Z3 × Z6), ¿hay alguna en la que D = 0 apague todos los campos con número bariónico, y además los estados que lo llevan no sientan la fuerza eléctrica, o vengan en parejas de la misma carga? Se decide con un programa lineal por cuerda y con la cuenta de estados sin masa de `relations16_window.py`. En M25, antes de seguir: calcular los acoplos QQ~d y QLd de su triplete ligero, porque las fuerzas lo ponen por debajo de 7·10¹¹ GeV.

## 13. Qué se ejecutó

En `scripts/`, con `PYTHONPATH=../../../src:.` y FORCES la salida de `asym_planes2_forces.py`:

```
python asym_planes_scan.py scan2.json 5.7 2                                  # 6 min
python relations16_forced.py scan2.json forced.json                          # 5 min
python relations16_window.py scan2.json forced.json FORCES.json window.json  # 6 min
python relations16_left.py scan2.json forced.json left.json
python relations16_margin.py scan2.json window.json margin.json              # 1 min
python -m pytest -c /dev/null --rootdir . relations16_test.py                # 9 pruebas, pasan
```

Datos: [relations16.json](../data/relations16.json). `ruff check` pasa. No ejecuté la batería general ni Lean. FORCES es el archivo de asym-planes-2, no rehecho. Tropiezos: la primera pasada fallaba por ruido de redondeo en las cargas (ahora van en enteros); otra confundía la carga −3 con la representación 3 (rehecha); y una tercera daba masas separadas a los dos miembros de cada pareja (rehecha).

# Declaración previa, tal como se subió

## Qué se calcula

Clase: 276 cuerdas (giro derecho (1/3, 1/3, 1/3), punto E6, tres familias) con sus 563 hipercargas exactas, k_Y ≤ 5,7, cargas en medios.

1. A = suma de cargas. D = 0 con campos neutros, con dos listas: todos, y solo los que no rompen el grupo que confina las cargas ±1/2.
2. **Obligado:** un conjunto S de campos está obligado si D = 0 no tiene solución con S apagado. Para cada clase de pareja con carga del Modelo Estándar, S = todos los neutros que le dan masa con tres campos. Tamaño: el menor valor posible del mayor |v|² de S.
3. **Prohibido en todo vacío:** un operador cuya carga no puede cancelarse con neutros que admitan D = 0. Lista: Q u H_u, Q d H_d, e L H_d, udd, QLd, LLe, QQQL, uude.
4. **Efecto peligroso obligado:** D = 0 solo con campos cargados; masas de quarks prohibidas; udd y QLd de orden uno entre estados que no pueden mezclarse; μ de todos los pares.

## La pregunta reservada

**¿Hay una cuerda en la que protón y fuerzas dejen una ventana finita para la masa del triplete, o ninguna, en todos sus vacíos?**

- **Cota inferior.** Solo cuenta si obliga a pesar a **todos** los tripletes d, no a dos de ellos. El protón (M > 7,6·10¹⁶ GeV) es orientativo: sus acoplos aquí no son los de SU(5).
- **Cota superior.** La cuenta a un lazo de R9551 (margen 0,3 en 1/α, 1/α de 40 a 1): la mayor masa del triplete más ligero que permite juntar las fuerzas.
- **Decide:** la existencia de solución del programa de las fuerzas con las parejas obligadas en su masa mínima o más. Sin solución para ningún 1/α: cuerda excluida. Un solo intento, con las 42 hipercargas que pueden juntar las fuerzas.
- **Espero:** ninguna excluida y ninguna ventana finita. Motivo: el tensor ε deja siempre sin masa una de cada tres copias, así que el triplete más ligero no debería tener cota inferior.
- **Lo refuta:** una cuerda en la que D = 0 obligue a pesar a todos los tripletes, o en la que las parejas obligadas quiten la unión de las fuerzas.

## La regla en papel que quiero probar

Por Green-Schwarz, la suma de cargas de los estados con color es A/12, como vector. Si todos los quarks y todas las parejas extra de color tienen masa, el producto de esas masas lleva n_i veces el campo i, con

    Σ n_i p_i = − A/12 − 3 q(H_u H_d)

D = 0 pide Σ |v_i|² p_i = − A/(48 π² α'). Es la misma dirección. De ahí espero:

- (a) si q(H_u H_d) = 0, los propios exponentes dan una solución de D = 0: |v_i|² = n_i/(4π²α');
- (b) un conjunto obligado S aparece en ese producto al menos 4π²α'·(menor suma de |v|² en S) veces, si H_u H_d es neutro bajo la carga que lo obliga. En c 28 serían 3;
- (c) en toda cuerda sin D = 0, algún quark o pareja con color queda sin masa a todo orden, o H_u H_d tiene la carga que falta.

Contraejemplo: una cuerda con los exponentes por debajo de (b), o sin D = 0 y con todas las masas de color permitidas y H_u H_d neutro. Se busca en las 563 hipercargas. Antecedente propio: R9131. La ambigüedad √2 en el tamaño del término anómalo no afecta a (a), (b) ni (c) salvo en el factor común.
