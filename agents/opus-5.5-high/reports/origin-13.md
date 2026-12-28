# ORIGIN 13: en D = 8 la media vuelta también existe, pero trae taquiones; y la protección de los hermanos del protón no fija D

> **Nota (integración 38, 28 de diciembre de 2026).** Registrado como R9040 a R9047. Repetida la prueba dirigida: pasa. A órdenes 8 a 24 es una búsqueda sin éxito, no una imposibilidad. La hipótesis H1 («familias = tres puntos de un plano») y la cuenta de planos quedan descartadas como explicación de D = 4.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9040 a R9049, solo propuestas. Continúa [origin-12.md](origin-12.md). Un autor, sin revisar. Teoría de perturbaciones, sin energía de vacío.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| D = 8, el plano derecho de 120°, y media vuelta de ese plano sin compensar por la izquierda | es siempre inconsistente: los niveles fallan en 1/2 | una elección que cuadre | Es demostración. Además, 128 elecciones al azar: fallan todas |
| Lo mismo, compensada, sobre SU(3)⁹ y SU(9)² × U(1)² | **existe**, es consistente y viola C | – | **Encontrado**: el falsador de la mitad «consistente» existe |
| Lo mismo, sin taquiones, orden 4 | **no hay ninguna** | una sin taquiones | Sí, lista completa de cuadrados: 4096 + 131072 + 512 |
| Lo mismo, órdenes 8 a 24 | no se deduce (salvo un caso a orden 8, lista completa) | una sin taquiones | Sí, búsqueda acotada: ninguna. **Queda abierto** |
| Tres familias = tres puntos de un plano; una media vuelta que no las separa | hacen falta **dos** planos internos, no tres | una media vuelta del mismo plano que no separe | Es demostración |
| Tres familias + la protección W → −W | **D no queda acotada** si las tres copias son un triplete de fuerza | tres copias quirales en una clase con un solo plano | **Encontrado**, en D = 8 |

## Resultado

1. **La media vuelta no es exclusiva de D = 4.** En D = 8 hay un solo plano derecho, así que no hay dos planos que intercambiar. Pero hay algo equivalente, y no es trivial. Se puede dividir por ello, y la cuerda resultante es consistente y distingue materia de antimateria.
2. **Las que encontré tienen taquiones.** A orden 4 es una lista completa. A orden mayor es solo una búsqueda acotada. No es una prueba de que D = 8 falle.
3. **Nada medido obliga al intercambio.** Tres familias, Higgs ligero, W → −W, el valor de k_Y y el nivel del color se consiguen sin él.
4. **La cuenta «familias + protección gastan planos» no fija D.** Da dos planos, no tres, y solo si las familias son puntos de un plano. Si son un triplete de fuerza, basta uno.

## 1. Qué es un intercambio con un solo plano

El plano derecho de 120° se puede escribir con tres letras, H₁, H₂ y H₃. La supercorriente es cos(√3 H₁) + cos(√3 H₂) + cos(√3 H₃), y el fermión del plano es ψ = exp[i(H₁ + H₂ + H₃)/√3].

**Intercambiar dos letras es dar media vuelta al plano.** Cambia ψ en −ψ y no toca la supercorriente. En D = 4 un intercambio de planos z₂ ↔ z₃ también es una media vuelta, la de z₂ − z₃. Es la misma operación, vista en otros ejes. *Simbólico.*

**Dos medias vueltas no son la identidad.** Un fermión del espacio-tiempo cambia de signo tras una vuelta entera. El cuadrado es (−1)^F, y la operación tiene orden 4 como mínimo.

### 1.1 Hay que compensar (R9040, simbólico)

Llamo σ a la media vuelta con lo que haga a la izquierda. Sean v su desplazamiento, n_L el número de direcciones izquierdas que refleja, y β el vector que recoge los signos de la red. Entonces σ² es el desplazamiento S₂ = 2v + β.

Supongo que σ² es (−1)^F y nada más. Entonces 2v = P − β, con P un momento físico que σ deja quieto. El nivel de σ, multiplicado por su orden 4, es

4E = P²/2 − P·β + β²/2 + (n_L − 1)/4 (módulo 1)

- P² es impar, porque P es un momento físico: el primer término da 1/2.
- P·β es entero.
- β²/2 + (n_L − 1)/4 es entero. Lo comprobé en los tres casos; no lo he demostrado para toda reflexión izquierda.

Queda 1/2, y tendría que ser 0. **Compensar no es una opción, es obligatorio.** Con esa última propiedad comprobada, el enunciado vale para estos tres casos.

### 1.2 Compensada, existe (R9041, numérico)

Miré tres casos: SU(3)⁹; SU(9)² × U(1)² reflejando una dirección izquierda; y el mismo intercambiando además los dos SU(9). A órdenes 4, 8 y 12:

- los niveles cuadran en todos los sectores
- las sumas de cargas cumplen la ley de anomalías de D = 8: Σ±q = 0 y Σ±q⁵ = (5/6) Σ±q³
- la violación de C sobrevive (Σ±q³ ≠ 0) en los dos primeros casos a los tres órdenes; en el tercero la vi solo a orden 8

La primera parte del falsador del encargo está encontrada.

### 1.3 Los taquiones (R9042 y R9043)

**Idea.** En los sectores de σ², muchos taquiones vienen en parejas que σ intercambia. De cada pareja, σ elimina una combinación y deja la otra. Esos taquiones no se pueden quitar: son *forzados*, y dependen solo de σ². Basta con mirar los cuadrados.

**Orden 4, lista completa:**

| | cuadrados | niveles no cuadran | con taquión forzado | sin él |
|---|---|---|---|---|
| SU(3)⁹ | 4096 | 2304 | 1791 | 1 |
| SU(9)² × U(1)² | 131072 | 65536 | 65535 | 1 |
| ídem, SU(9) intercambiados | 512 | 256 | 255 | 1 |

En los tres, el único que queda es (−1)^F puro, que es justo el prohibido por 1.1. **A orden 4 no hay ninguna sin taquiones**, para estas tres reflexiones izquierdas. *Numérico, enumeración completa.*

**Órdenes mayores, búsqueda acotada:**

| caso | orden | cuadrados sin taquión forzado | qué pasa con ellos |
|---|---|---|---|
| SU(9)², intercambiados | 8 | solo (−1)^F, **lista completa** de 262144 | inconsistente |
| SU(9)², intercambiados | 12 y 16 | sí (15 y 1 comprobados) | sus 512 mitades fallan **todas** en 1/2 |
| SU(3)⁹ | 8, 16, 24 | ninguno en 109 descensos; el mínimo es 8 | – |
| SU(3)⁹ | 12 | sí (2 comprobados) | sus 4096 mitades fallan **todas** en 1/2 |
| SU(9)² × U(1)² | 8, 12, 16, 24 | sí, 11 en 157 descensos | consistentes, pero con taquiones: 48, 48, 45 y 47 como mínimo |

Los recuentos de taquiones suman momentos y cuentan uno de cada dos sectores conjugados.

*Numérico. «No encontrado» no es «no existe».* En SU(9)² sí hay cuadrados limpios de orden mayor, así que ahí el argumento de los forzados no basta. Casi todos los taquiones que quedan están en los sectores impares.

**Un patrón sin explicar.** En los otros dos casos, todo cuadrado limpio que encontré es inconsistente, y siempre falla en 1/2, igual que (−1)^F. No sé por qué. Si fuera un teorema, cerraría esos dos casos a todo orden. *Idea por comprobar.*

**Una vía que no cierra.** Busqué relaciones enteras entre los recuentos de estados ligeros. Hay 9, exactas en 147 cuerdas. Permiten cero taquiones a orden general, así que no hay obstrucción por ese camino (R9044, *numérico*).

## 2. ¿Qué obligaría al intercambio?

**Nada de la lista del encargo.** Lo que encuentro en los modelos guardados:

| propiedad | ¿obliga al intercambio o a la media vuelta? | por qué |
|---|---|---|
| 3 familias | no | tres puntos de un plano o tres letras: sin intercambio |
| W → −W, que protege μ y el protón | pide media vuelta, **pero como simetría sobrante** | ver abajo |
| color a nivel 2, k_Y | no | se puede intercambiar bloques solo a la izquierda, en cualquier D |

**La protección nunca está en el grupo por el que se divide.** Con supersimetría, todo elemento de ese grupo deja quieta una supercarga. La operación que cambia W en −W la multiplica por ±i. No puede estar en el grupo. El intercambio de origin-12 sí está. **Son dos cosas distintas, y la protección no puede exigir la de origin-12.** *Simbólico (R9045).*

**En los modelos guardados la protección es una media vuelta de un solo plano** (R7382, ya registrado):

| lista | con W → −W | conserva el Modelo Estándar |
|---|---|---|
| 78 | 51 | 49 |
| 91 | 28 | 23 |
| primeros 25 de wide-2 | 14 | 3 |
| primeros 70 de wide-2 | 17 | 6 |

En esas listas, el intercambio de dos planos no conserva nunca el Modelo Estándar. En M1 y en SU(3)⁷ el intercambio está en el grupo y no es una protección. Cuidado: parte de los casos lleva la media vuelta puesta por construcción.

## 3. La cuenta de planos

### 3.1 El enunciado que sí vale (R9046, simbólico)

Hipótesis:

- **H1**: las tres familias son los tres puntos quietos de un plano de 120°.
- **H2**: hay una media vuelta exacta que trata igual a las tres.

**Entonces la media vuelta es de otro plano, y hacen falta al menos dos planos internos: D ≤ 6.**

La razón: media vuelta lleva el punto x a −x. De los puntos 0, 1 y 2 deja quieto el 0 y cambia el 1 con el 2. Tres se parte en 2 + 1. Mover el origen no lo arregla: lo comprobé en las 9 medias vueltas posibles. Es lo que se ve en la clase w-minus, donde la media vuelta es del plano de las familias y las separa.

**Con violación de C se llega a D = 4**, porque CPT solo la permite en D = 4 y 8. No he usado supersimetría.

### 3.2 Por qué no es una explicación de D = 4

- **La cuenta es dos, no tres.** D = 6 la cumple: tres puntos en un plano y media vuelta del otro. Lo que quita D = 6 es la violación de C, que ya se sabía (R8300).
- **Con supersimetría sobra.** W → −W solo tiene sentido con supersimetría. Y con supersimetría más violación de C ya sale D = 4 sin contar planos (R8226, *heurístico*, con R8300).
- **H1 es la hipótesis escondida.** Sin ella hay contraejemplo.

### 3.3 El contraejemplo, en D = 8 (R9047, numérico)

Parto de SU(3)⁹. Hay una clase de fermiones con cargas (3, 3, 3) bajo tres de los SU(3), y la media vuelta deja quietos los tres.

Pongo la compensación solo en el tercero, con cargas (1/4, 1/4, −1/2). El tercer SU(3) se rompe a SU(2) × U(1), y sobrevive

**(3 copias) × (3 colores) × (2 de SU(2))**

Son dobletes de quark repetidos tres veces. **Las tres copias quedan en la misma clase, con un solo plano interno.** El cálculo da 24 estados para cada copia (6 cargas por 4 espines), a orden 8, y viola C.

Tres avisos:

- Esa cuerda tiene taquiones. Sirve contra la cuenta de planos, no como mundo posible.
- Las copias son un triplete de una fuerza. Habría que romperla para que los quarks tengan masas distintas.
- Los quarks de D = 8 tienen además el problema de anomalías de R8221. Eso los descarta por otro motivo, no por la cuenta de planos.

### 3.4 Más ataques

- **«Plano» depende de los ejes.** Un intercambio de z₂ y z₃ es media vuelta de z₂ − z₃. Contar planos solo tiene sentido si el grupo respeta una partición fija.
- **Giros asimétricos.** La multiplicidad puede salir de la raíz de un índice de red, sin puntos en ningún plano. H1 no se aplica. *Argumento, sin ejemplo calculado.*
- **La media vuelta es sobrante, no parte del grupo.** Puede romperse en el vacío. Que sea exacta es otra hipótesis.

## 4. Qué hipótesis tocaría quitar ahora

La que más trabaja es **que las familias nazcan de la geometría de un plano**. Sin ella caen la cuenta de planos y las rutas que empiezan por «tres puntos». Antes de salir de la teoría de perturbaciones quitaría esa: preguntar qué exige tener tres copias *sin* decir de dónde salen. Después va la de un lazo. Los taquiones de la sección 1 son un hecho a nivel árbol y no los arregla. Pero todo lo que dice «dimensión estable» a un lazo sin supersimetría es provisional. Que izquierda y derecha estén factorizadas no se ha usado como restricción aquí: los giros compensados ya las mezclan.

## Límites

- Solo tres reflexiones izquierdas. El grupo de SU(3)⁹ tiene también isometrías izquierdas de orden 6 y 8 que no miré.
- Solo el plano de 120° con tres letras.
- Órdenes de 8 a 24: búsqueda acotada, unos minutos por caso, con puntos de partida al azar.
- La tabla de protección usa resultados ya registrados. No la recalculé.
- arXiv:2406.00185 construye cuerdas sin supersimetría ni taquiones en 4, 6 y 8 dimensiones. Solo abrí sus primeras páginas y no he comparado las listas. No afirmo que nada de aquí sea nuevo.

## Correcciones durante el trabajo

- Las primeras búsquedas a orden 8 o más contaban de menos: en los sectores que no son su propio conjugado faltaba la mitad de las clases. Los números de aquí son de la versión corregida.
- A orden 12 faltaba una proyección. La ley de anomalías lo delató.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9040 | symbolic | *D = 8: a half turn of the right plane whose square is exactly (-1)^F fails level matching by 1/2 in SU(3)^9 and SU(9)^2 x U(1)^2 (three left reflections; one integrality checked case by case)* |
| R9041 | numerical | *D = 8: half turns compensated on the left are consistent on SU(3)^9 and SU(9)^2 x U(1)^2 and can violate C* |
| R9042 | numerical | *D = 8, order 4: every compensated half turn of the three cases has a tachyon (complete list of 135680 squares); same at order 8 with the two SU(9) exchanged (262144 squares)* |
| R9043 | numerical | *D = 8, orders 8 to 24: no compensated half turn without tachyons in a bounded search; not a proof* |
| R9044 | numerical | *Nine integer relations between counts of light left states, exact on 147 strings, allow zero tachyons at general order* |
| R9045 | symbolic | *In a supersymmetric orbifold a symmetry with W -> -W is never an element of the orbifold group* |
| R9046 | symbolic | *Three families at the three fixed points of a plane and an exact half turn that does not separate them need two internal planes* |
| R9047 | numerical | *D = 8 counterexample: three copies as a gauge triplet, (3,3,2), stay in one class under a half turn of the only plane; the string has tachyons* |

R9048 a R9059 quedan sin usar.

## Siguiente paso

Cerrar o encontrar el caso SU(9)² × U(1)² a orden 8. Hay cuadrados limpios: listar todos salvo simetría de los dos SU(9), y para cada uno las 2¹⁷ mitades. Es finito. Si sale una sin taquiones, D = 8 pasa el criterio de media vuelta. Si no, la casilla de D = 8 queda cerrada a orden 8.

## Cómo repetirlo

```
export PYTHONPATH=src:agents/opus-5.5-high/scripts OPENBLAS_NUM_THREADS=1
python agents/opus-5.5-high/scripts/origin13_search.py complete 0 4   # casos 0, 1, 2
python agents/opus-5.5-high/scripts/origin13_search.py climb 1 8 200 1  # caso, orden, segundos, semilla
python agents/opus-5.5-high/scripts/origin13_search.py roots 2 12 25 1
python agents/opus-5.5-high/scripts/origin13_planes.py
python agents/opus-5.5-high/scripts/origin13_counts.py sample OUT.pkl   # y luego: solve OUT.pkl
pytest -o addopts= agents/opus-5.5-high/scripts/origin13_test.py
```

## Líneas para el mapa

- **D = 8 dividida por una media vuelta compensada, orden 4**: cerrada (tres casos). Siempre queda un taquión.
- **Lo mismo, órdenes 8 a 24**: abierta. Consistente y viola C; todas las encontradas tienen taquiones.
- **«La protección W → −W obliga al intercambio»**: cerrada. La protección es una simetría sobrante, no está en el grupo.
- **«Familias + protección cuentan planos y fijan D»**: cerrada como explicación. Da dos planos, y ninguno de más si las copias son un triplete.
