**Decisión del 4D que esta nota cambia:** si la próxima cuerda base sale del punto A2³ con un solo giro (1/6, 1/6, −1/3). **No.** El giro existe y la simetría W → −W también, pero en ninguna de las cuerdas probadas trata igual a las tres familias y protege a la vez un par de Higgs. M33 sigue siendo la base.

# Z4R-BUILD: la simetría que cambia el signo de W, buscada dentro del propio giro

> **Nota (integración 57, 29 de diciembre de 2026).** **Continuado en [z4r-shift.md](z4r-shift.md).** El 0 de 207 es de la lista guardada. Con un desplazamiento más de orden 3 salen once cuerdas con la simetría exacta y un par de Higgs protegido (R10480). La mejor, M45, cae por su grupo oculto.

> **Nota (integración 55, 29 de diciembre de 2026).** Registrado como R10240 a R10246. Recontado desde los datos: 28 297 y 28 257 clases, 1 091 y 747 con tres familias, 229 casos, 207 examinados y 0 limpios; 51 y 108 por origen de los Q. El fichero de datos guarda cuatro de las cinco cuerdas con familias iguales; la quinta, SU(3) × SU(2)² × SU(2)₄ × SO(10)₂, sale de `z4r_build_near.py` y se ha leído en su registro. No es una exclusión de la clase: faltan tres redes, 3 666 desplazamientos y parte de las hipercargas.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10240 a R10246 (R10247-R10259 libres). Rama `opus-5.5-high/z4r-build`. Sitios 1 y 3. Un autor, sin revisión.

## 1. Resultado

**Lo que falla, primero.**

- **Ninguna cuerda pasa el examen de clases.** De 229 casos con tres familias y k_Y pequeña, 207 se han podido examinar enteros y **0** tienen la simetría pedida: materia 1/4, Higgs 0, W cambia de signo y todas las parejas de más con masa de W. En 19 la media vuelta mueve el color, la fuerza débil o Y. Quedan 3 sin decidir. *Numérico.*
- **Falta el Higgs, incluso donde las familias salen iguales.** Hay 5 cuerdas donde Q, u, d, e y L de las tres familias tienen todas la clase correcta. En ninguna sobra un par de Higgs protegido.
- Por eso no hay finalista, y no he hecho las cuentas del paso 3 (mezcla, neutrinos, operadores del protón, D = 0).

**Lo que sale bien.**

1. **La conjetura es cierta.** En 20 de las 23 redes izquierdas de nuestra lista hay **28 297** desplazamientos que casan con el giro, con una SU(3) y una SU(2). De ellos, 28 257 tienen una media vuelta que cambia el signo de W y conserva una SU(3) y una SU(2). *Numérico, lista completa por clases, sin sorteos.*
2. **Hay muchas con tres familias:** 1 091 desplazamientos con la media vuelta del plano 3 y 747 con la de los planos 1 o 2. Muchos repiten el mismo espectro.
3. **Se ve por qué falla.** Las tres copias de un quark vienen de sitios que la media vuelta distingue. Está en el apartado 3.

### Impuesto y deducido

| Enunciado | Tipo | Confianza | Contraejemplo que lo tumbaría |
|---|---|---|---|
| Punto A2³, giro (1/6, 1/6, −1/3), un solo generador, supersimetría | IMPUESTO | – | otro punto u otro giro |
| Clases: materia 1/4, Higgs 0, W 1/2; parejas de más con masa de W | IMPUESTO | – | aceptar parejas con la masa de las supercompañeras |
| k_Y ≤ 11/3 (dividida por el nivel débil) | IMPUESTO | – | – |
| La izquierda que casa existe | DEDUCIDO | numérico | encontrado: 28 297 |
| La media vuelta es una simetría de las cuerdas examinadas | DEDUCIDO | numérico, 0 fallos en 205 060 acoplos | un acoplo cúbico que la viole |
| Ninguna de las 207 tiene la simetría limpia | DEDUCIDO | numérico, búsqueda exacta | un elemento de orden 4 que se nos escape |
| Tres copias del sector T4 no pueden ser las tres iguales | DEDUCIDO | simbólico, con la hipótesis del apartado 3 | copias distinguidas por otra carga |

## 2. Qué se ha contado

**El giro.** A la derecha hay tres planos, cada uno una red de triángulos. Giramos los dos primeros 1/6 de vuelta y el tercero −1/3. La suma es 1/6 + 1/6 − 1/3 = 0, y por eso queda una supersimetría. Girar 1/6 un triángulo intercambia sus dos clases no triviales, así que la izquierda tiene que intercambiarlas también. Ese intercambio, más un desplazamiento h, es el giro izquierdo.

**La media vuelta.** Girar medio plano multiplica W por −1. Es una simetría si la izquierda la puede acompañar.

| Paso | Quedan |
|---|---:|
| Desplazamientos h que casan, con SU(3) y SU(2), en 20 redes | 28 297 |
| Con media vuelta que conserva una SU(3) y una SU(2) | 28 257 |
| … de un solo plano o de los tres (espectro calculado) | 24 591 |
| … solo combinada con el cambio de los planos 1 y 2 (**sin mirar**) | 3 666 |
| Tres familias con hipercarga | 1 838 |
| Casos distintos con k_Y ≤ 11/3 | 229 |
| Examinados | 207 |
| **Con la simetría limpia** | **0** |

«Casos distintos» agrupa los que tienen la misma red, el mismo grupo, los mismos niveles, la misma k_Y y el mismo número de campos. De cada grupo se examina uno; en las primeras redes, uno por espectro exacto.

**No es una clase nueva.** El informe target-symmetry la daba por no construida, y no lo está: es nuestra clase A2³ (R6475, R6520, R7380), la de M1, M6 y M14. Lo nuevo es quitar el segundo giro, de orden 3, y admitir otros niveles de color y fuerza débil.

## 3. Por qué falla

La clase dice cuánto gira cada campo: 1/4 es un cuarto de vuelta. Pedimos 1/4 para las tres copias de cada quark.

**Si las tres copias vienen del sector T4** (51 de los casos examinados): están en los tres puntos fijos de un plano. La media vuelta deja uno quieto y cambia los otros dos. Dos campos que se cambian entre sí tienen clases c y c + 1/2. Si una es 1/4, la otra es 3/4, y no pueden ser las tres iguales. *Simbólico, si nada más distingue las copias; las 51 fallan.*

**Si hay una copia por plano** (108 casos): la media vuelta gira solo un plano, y esa copia se lleva medio giro de más. A veces otra carga lo compensa, y Q, u y e salen iguales. Entonces fallan d y L, que vienen de T4: en varias cuerdas **salen bien por separado, pero en ninguna a la vez**. *Numérico; 0 de 108.*

**Las cinco que igualan las familias** tienen algo más: copias de sobra de Q, u o e, que permiten elegir. La tabla da las parejas que se quedan sin masa de W.

| Grupo, sin contar los U(1) (el subíndice es el nivel si no es 1) | k_Y | parejas d | pares de dobletes | Higgs protegido |
|---|---|---|---|---|
| SU(3) × SU(2)⁴ × SU(2)₄² × SU(4) × SU(5), dos cuerdas | 5/3 | de 0 a 3 | de 1 a 4, clase 1/2 | no |
| SU(3) × SU(2)³ × SU(2)₄² × SU(4) × SU(5) | 5/3 | de 0 a 3 | de 1 a 4, clase 1/2 | no |
| SU(3) × SU(2)² × SU(2)₄ × SO(10)₂ | 5/3 | 3 | 2, clase 1/2 | no |
| SU(3)² × SU(2) × SU(2)₄ × SU(4) × SO(10) | 11/3 | 1 | 0 | no |

- Un doblete de clase 1/2 **no sirve de Higgs**: Q u H_u sumaría 1/4 + 1/4 + 1/2 = 1, y W pide 1/2. No daría masa al top.
- En las cinco, y en todos sus elementos, el número de parejas d menos el de dobletes es impar. Es lo que piden las anomalías con un axión (3 − d y 2 − h deben tener la misma paridad). *Comprobación que no se había impuesto.*

**La columna de las fuerzas ocultas.** Hay una cuerda con justo lo que pide dilaton-target: k_Y = 5/3 y ocultas SU(3) × SU(5) × SU(2)₂. Está en la red 13 (bloques E6² A2⁵). También falla: d bien o L bien, no los dos. *Ordena, no excluye.*

## 4. M6

El paso 4 solo hacía falta si no había giros. La respuesta corta es **no**. R7442 ya contó **todos** los subconjuntos de campos encendidos que conservan la simetría: siempre sobra al menos una ecuación, así que quitar o añadir un campo no la equilibra. R7553 y R7577 lo repiten con los coeficientes exactos calculados. Vale para coeficientes sin relaciones ocultas. No he recalculado nada.

## 5. Recomendación

**No resolver ninguna de estas cuerdas. Falta un ingrediente: un H_u de clase 0 sin compañero de masa, junto con familias que no sean las tres copias que la media vuelta separa.**

El sitio barato para buscarlo son las cinco cuerdas de la tabla con **un desplazamiento más de orden 3**. Ya igualan las familias, y ese segundo giro es lo que tienen M6 y el contenido 10, los únicos con la simetría limpia. Si no aparece, M33 sigue sin ella.

**Siguiente paso exacto:** añadir ese desplazamiento de orden 3 a las cinco, y pasar el mismo examen pidiendo un par de dobletes de clase 0. Un minuto por cuerda.

## 6. Libro de cuentas

| Tipo | Contenido |
|---|---|
| Elegido | el punto A2³, el giro, un generador, k_Y ≤ 11/3, las clases pedidas |
| Reproducido | ninguna medida. Tres familias es un filtro, no una predicción |
| Reservado | masas, mezcla, vida del protón, unión de las fuerzas: sin tocar |

**Estados del mapa.**

- A2³ con un solo giro 1/6, para la simetría limpia: **apartado** (0 de 207; quedan casos sin mirar).
- Las cinco cuerdas con familias iguales: **abierto**, como punto de partida para el desplazamiento de orden 3.
- M6: sin cambios. M33: sin cambios, sigue de base.

**Correcciones a trabajo anterior.** target-symmetry, apartados 4 y 6: «punto A2³ con ángulos 1/6, sin construir» debe decir que es la clase A2³ ya registrada. La conjetura de que existe una izquierda que case queda confirmada.

## 7. Comprobaciones y límites

Comprobado:

- Anomalías de todas las cuerdas con espectro calculado: 24 591, desajuste menor que 10⁻⁶.
- El espectro neto coincide carga a carga con un segundo programa nuestro en 2 cuerdas de cada una de las redes 0 a 11 con candidatos.
- La media vuelta respeta los acoplos cúbicos exactos: 205 060 comprobaciones, 0 fallos. Con el signo de W equivocado fallan todos; con un campo cambiado, falla alguno.
- El buscador encuentra un elemento plantado al azar en 299 de 299 pruebas; en otras 3 no salió ninguno que plantar.
- En 28 casos los campos ligeros no bastaban para fijar las fases. Lo arreglé añadiendo la red izquierda completa; resuelve 27. En dos cuerdas donde los dos métodos valen, dan lo mismo.

Límites:

- Redes 17, 19 y 20 sin enumerar: demasiado lentas. Tampoco se han mirado los 3 666 desplazamientos cuya única media vuelta cambia los planos 1 y 2.
- En 373 cuerdas la búsqueda de la hipercarga se cortó. Otras soluciones tienen una dirección de Y libre, 419 en total, y no se han examinado.
- Agrupar por grupo, niveles y número de campos supone que los del mismo grupo son equivalentes. No lo he comprobado uno a uno.
- Solo elementos de orden 4. La versión de orden 9 (W de clase 1/3, con k_Y = 2 o 3) no se ha probado aquí.
- Con las parejas que esperan a la masa de las supercompañeras solo he mirado las clases 0 y 1/2, y hasta 3 parejas d y 4 dobletes.
- Un solo autor y un solo código para el examen de clases.

## 8. Títulos propuestos para el registro

- **R10240** (numerical): In 20 of the 23 left lattices of the A2^3 class the one-generator twist (1/6, 1/6, -1/3) has 28,297 classes of shifts with an SU(3) and an SU(2); 28,257 have a half turn with W -> -W that keeps an SU(3) and an SU(2).
- **R10241** (numerical): 1,838 of the 24,591 shifts with a single-plane or three-plane half turn have three net families and a hypercharge; they reduce to 229 cases with k_Y / k_2 <= 11/3.
- **R10242** (numerical): None of 207 cases tested has an order-4 element with matter 1/4, Higgs 0, W -> -W and every other charged pair massive from W; in 19 the half turn moves the Standard Model frame, 3 are undecided.
- **R10243** (symbolic): Three copies of a field at the three fixed points of the reflected plane cannot have the same class under a half turn: two are exchanged and their classes differ by 1/2.
- **R10244** (numerical): Five strings give the three families equal classes; what is left without a W mass is triplet pairs and doublets of class 1/2 or one triplet pair, never an unpaired Higgs pair of class 0.
- **R10245** (numerical): The exact lift of the half turn holds on 205,060 cubic couplings; the full left lattice fixes the phases when the massless fields do not.
- **R10246** (numerical, reading of R7442, R7553, R7577): The F count of M6 cannot be balanced by adding or removing a field, for generic coefficients.

Datos: `agents/opus-5.5-high/data/z4r_build.json`. Programas: `agents/opus-5.5-high/scripts/z4r_build_*.py`.
