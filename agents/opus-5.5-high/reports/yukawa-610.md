# Modelo 610: masas, Yukawas y protón

## Resultado

**Primero, el problema.** El punto racional de los modelos 610 y 607 está justo en el borde de una región con taquiones. Cualquier movimiento pequeño de los 16 módulos del toro, en cualquier dirección, crea un taquión. En el 42 pasa lo mismo (R6061). *Corrección del 22 de diciembre de 2026: una versión anterior daba en el 42 un subespacio seguro de 4 direcciones, porque no miraba el sector θ²h.* R6050 sigue siendo cierto como estaba escrito (no hay taquiones *en ese punto*), pero el punto es un equilibrio inestable a nivel árbol, no un mínimo.

**Lo bueno.** Las reglas de selección permiten a la vez:

1. un Yukawa del top Q uᶜ H **sin ningún valor esperado extra**; en la órbita 5 supersimétrica hacían falta cinco;
2. masa con un solo valor esperado para todos los pares sobrantes de tipo Q, uᶜ, dᶜ, L y eᶜ: rangos 2, 2, 14, 20 y 2, los que hacían falta;
3. un conjunto común de valores esperados que hace las dos cosas, rompe los diez bosones de Cartan extra y deja color, débil y **Y sin masa**, también con el axión.

**Lo que falla o queda abierto.**

* El par exótico (3,2)₋₅ + (3̄,2)₅ y los fermiones triplete débil y octete de color no reciben masa con uno ni con dos valores esperados.
* La matriz up tiene rango 2 como máximo hasta dos valores esperados: un quark up queda sin masa a ese orden.
* Todos los vacíos encontrados con los cinco rangos encienden campos que son fuente de términos cúbicos del potencial. **No son soluciones de las ecuaciones de movimiento comprobadas.**
* El protón no está protegido por ninguna simetría.

**Todo son reglas de selección, no amplitudes.** Un término permitido puede tener coeficiente cero.

## 1. Estados y etiquetas (*numerical*)

El motor exacto se ha repetido en el sistema en el que el giro derecho también es un desplazamiento (secciones 8 y 26 de la nota). Cada estado tiene sector (a, al), 14 cargas, momento H r y momento derecho p de A₂ + D₄. Los 400 fermiones coinciden con la tabla guardada; hay 1084 escalares reales y la violación de anomalías es 10⁻¹⁴.

* **Hipercarga confirmada:** 6Y = (0,0,0,0,−3,−4,1,−2,5,−1,−6,0,0,0), con k_Y/k_2 = 5/3 y Tr Y = 0.
* Fermiones (campo, conjugado): Q 5+2, uᶜ 5+2, dᶜ 17+14, L 23+20, eᶜ 5+2, (3,2)₋₅ 1+1, triplete débil 1, octete 1.
* Escalares: 39 dobletes de Higgs complejos, 382 estados reales neutros bajo el Modelo Estándar, y 41 + 9 tripletes de color complejos (6Y = −2 y 4).

En dimensión del grupo oculto SU(2) × SU(2) × SU(3), los sobrantes son:

| | representaciones (campo) | conjugados |
|---|---|---|
| Q, uᶜ, eᶜ | 1+1+1+2 | 1+1 |
| dᶜ | 5 singletes, 6 dobletes | 8 singletes, 3 dobletes |
| L | 5 singletes, 9 dobletes | 8 singletes, 6 dobletes |

## 2. Reglas

Amplitud fermión–fermión–(n+1) escalares, *pictures* −½, −½, −1, …, con n cambios:

* a suma 0 mod 6, al suma 0 mod 2, y las 14 cargas suman cero;
* (p, r) suman cero tras n pasos. Cada paso necesita un polo simple en su campo: p·α ± rᵢ = −1, o −½ en un fermión. Tiene que cuadrar para toda elección de los n campos que lo llevan;
* con dos cambios o más existen además términos k·ψ k′·ψ, con etiquetas que suman cero sin pasos. Van aparte.

Son condiciones **necesarias**. No se ha comprobado la conservación del momento izquierdo en las 10 direcciones que no son de Cartan. Las componentes del grupo oculto se tratan como campos separados.

**Validación en la órbita 5 supersimétrica:**

| control | resultado |
|---|---|
| términos cúbicos del superpotencial | 792; cada uno aparece con cualquiera de sus tres campos como escalar |
| recuento independiente (`cubic_check`) | 702/3 + 1674/3 = 792 |
| trilineales entre escalares | 0, como exige la supersimetría |
| Q dᶜ H_d, uᶜdᶜdᶜ y L eᶜ H_d | grados 3, 3 y 4 |
| Q uᶜ H_u | 0 a grados 6 y 7; aparece a grado 8 (cinco valores) |

En el 610, los 8458 acoplos cúbicos son invariantes bajo las reflexiones de Weyl del grupo sin romper.

## 3. Yukawas (*numerical* para las reglas)

Rangos máximos, contando todos los estados, ligeros o pesados:

| matriz | cúbica, todos los dobletes | cúbica, un solo doblete | con un valor esperado más |
|---|---:|---:|---:|
| up | 2 | 1 | 2 |
| down | 4 | 2 | 5 |
| leptones cargados | 4 | 2 | 5 |

La matriz up tiene forma de estrella: 8 entradas, todas con el Q o con el uᶜ del sector (3,0). Por eso su rango es 2. No crece tampoco con dos valores esperados. Ninguna simetría prohíbe el tercero a todo orden.

**Proyección sobre los estados ligeros.** Un acoplo cúbico entre estados que se hacen pesados no sirve, así que se han hecho las tres proyecciones: núcleo izquierdo, núcleo derecho y dobletes de Higgs que siguen sin masa tras los trilineales H H′* φ. Con coeficientes al azar:

* con todos los campos neutros encendidos no sobrevive ningún doblete;
* en 2138 conjuntos comunes, elegidos al azar entre los que cumplen el apartado 4, 1157 dejan un Yukawa up y 248 dejan up, down y leptón a la vez;
* ejemplo con 22 campos: queda **un solo doblete** sin masa, y con él los rangos sobre los fermiones ligeros son 2 (up), 1 (down) y 1 (leptón). No cambia con tres juegos de coeficientes;
* ejemplo con 15 campos, el conjunto más pequeño encontrado: quedan 7 dobletes y ninguno tiene Yukawa. Es el fallo que había que vigilar.

## 4. Pares sobrantes y U(1)

**El par (3,2)₋₅.** Sus cargas gauge se cancelan, así que ninguna carga lo prohíbe. Lo impide el **momento derecho**: el escalar que haría falta tiene r² + p² = 3, y los escalares sin masa tienen 1. Lo mismo vale para el triplete y el octete. Con dos valores esperados no hay término. Con tres aparecen etiquetas que suman cero (108 combinaciones), pero solo de tipo k·ψ k′·ψ, que a momento cero no dan masa salvo que un polo lo compense. No hay simetría que lo prohíba a todo orden. Si el primer término fuera de tres valores, la masa sería como mucho ~v³/M_s²: 10⁻³ M_s para v = 0,1 M_s (*heuristic*). Los tres juntos, con un singlete, tienen los números cuánticos de un adjunto de SU(5).

**Los demás pares.** Los rangos 2, 2, 14, 20 y 2 salen con un solo valor por término. En los dos ejemplos guardados se obtienen por eliminación triangular, así que valen para *cualquier* valor no nulo de los coeficientes permitidos.

**Restricción de sector.** Con solo valores de al = 0 los rangos cúbicos bajan a 1, 1, 4, 10 y 1. En ese caso queda exacta una paridad Z₂ (al), y el índice neto de tres familias está entero en al = 1. La entrada Q uᶜ con las dos familias en al = 1 no aparece hasta dos valores esperados. Por eso el top necesita campos con al = 1.

**U(1).** Los campos neutros rompen las 10 direcciones extra. El U(1) anómalo es el generador proporcional a Tr q. En unidades enteras vale 0 en los tres Q, los tres uᶜ y los tres eᶜ de (3,1), 4/3 en los seis dᶜ y seis L de (1,1), y ±1 en otros. Es ortogonal a Y. La matriz de masas abeliana, con el axión, deja 4 bosones de Cartan sin masa en los dos ejemplos: color (2), débil (1) e Y.

**El precio.** El potencial de árbol tiene trilineales: 9496 permitidos, 1492 solo entre campos neutros. Si se exige que ningún par encendido sea fuente de un trilineal, sin cancelaciones, un programa entero exacto da como mucho:

| | máximo sin fuentes | necesario |
|---|---:|---:|
| total de pares con masa cúbica | 24 | 40 |
| dᶜ | 11 | 14 |
| L | 14 | 20 |
| Q = uᶜ = eᶜ = 2 a la vez | imposible | sí |

Los conjuntos de 15 y 22 campos tienen 17 y 51 pares fuente. Haría falta que las fuentes se cancelaran entre sí, o completar con masas de grado mayor. No se ha comprobado. Además, las masas² lineales en los valores salen en parejas ±: 19 dobletes y 19 tripletes de color del ejemplo de 22 campos serían taquiónicos si los términos cuárticos no lo compensan.

## 5. El borde taquiónico (*numerical*, más un argumento corto)

En el sector h hay 1792 vectores con p_L² = 2 y p_R² = 1, de los que θ² elimina 316; los demás dan los 290 escalares sin masa de ese sector; su masa² es proporcional a p_R² − 1. Los módulos mezclan 8 direcciones izquierdas con 2 derechas. A primer orden p_R² cambia en 2 p_L·ε·p_R. En el 610 y el 607 los tensores p_L ⊗ p_R **suman cero y generan las 16 direcciones**. Para todo ε ≠ 0 hay entonces algún vector cuya masa² baja de cero. Con un desplazamiento de 0,05, p_R² − 1 = −0,095. Los trilineales módulo × χ × χ′* de las reglas de selección dicen lo mismo por otro camino.

No se ha buscado si hay otra región sin taquiones a distancia finita. Tampoco si las masas a un lazo estabilizan el punto.

## 6. Protón

* **Cuatro fermiones sin valores esperados** (productos de componentes permitidos): Q Q Q L 540, uᶜuᶜdᶜeᶜ 90, Q Q uᶜ* eᶜ* 48, Q L uᶜ* dᶜ* 624. Solo el último existe con los cuatro campos en al = 1 (168).
* **uᶜdᶜdᶜ y Q L dᶜ** existen como acoplos cúbicos fermión–fermión–escalar con los tripletes escalares.
* **Tripletes de 6Y = −2:** 16 de los 41 tienen a la vez dos acoplos que juntos violan el número bariónico (12 con Q L y uᶜdᶜ, 2 con Q Q y Q L, 2 con uᶜeᶜ y uᶜdᶜ). Los 9 de 6Y = 4 no se acoplan a los pares buscados.
* En el ejemplo de 15 campos, tres tripletes median Q L uᶜ* dᶜ* entre fermiones ligeros.
* **Escala** (*heuristic*): con acoplo y y masa m, la amplitud es y²/m². El límite ~10⁻³² GeV⁻² pide m ≳ y · 10¹⁶ GeV. Los operadores de contacto a la escala de la cuerda (4 · 10¹⁷ GeV) son compatibles con eso. El peligro son los tripletes escalares: los del ejemplo de 22 campos dejan 9 + 3 sin masa a orden lineal.

## Estado de cada afirmación

| afirmación | estado |
|---|---|
| estados, etiquetas, hipercarga | *numerical* |
| términos prohibidos hasta el orden indicado | *numerical*, exacto a nivel árbol dadas las reglas |
| términos permitidos y rangos de los Yukawas | *numerical* como cota superior; coeficientes sin calcular |
| Y sin masa en los dos ejemplos, con el axión | *numerical* |
| borde taquiónico | *numerical* |
| existencia de un vacío con esos valores esperados | *conjecture* |
| escalas del protón y del par (3,2)₋₅ | *heuristic* |

## Límites

* Ninguna amplitud calculada; las relaciones entre coeficientes por el grupo oculto no se han impuesto.
* Muestra al azar de conjuntos, no una enumeración. No se ha demostrado que 15 sea el mínimo.
* Planitud D y potencial cuártico sin comprobar en los ejemplos.
* Un modelo y una lectura de Y, la de k_Y mínimo; hay 53 familias de soluciones.

## Reproducir

* [`e6_no_susy_yukawa_states.py`](../scripts/e6_no_susy_yukawa_states.py): estados (3 min).
* [`e6_no_susy_yukawa.py`](../scripts/e6_no_susy_yukawa.py): reglas, rangos, los dos ejemplos y el protón. Datos en [`e6_no_susy_yukawa.json`](../data/e6_no_susy_yukawa.json).
* [`e6_no_susy_moduli_edge.py`](../scripts/e6_no_susy_moduli_edge.py): borde taquiónico.

Con `--search N` se repite la búsqueda al azar de conjuntos comunes, y con `--top` el control de grados del top. Los recuentos con tres valores esperados, las dimensiones ocultas, el control de Weyl y los tres tripletes del ejemplo de 15 campos se hicieron con código auxiliar que no está en el repositorio.

## Títulos propuestos para el registro

1. *Model 610: selection rules allow a cubic top Yukawa and cubic masses for all extra Q, u, d, L, e pairs in a common background with massless hypercharge; the (3,2)_{-5/6} pair stays massless up to two vevs.*
2. *The rational point of the non-supersymmetric models 607 and 610 is on the edge of a tachyonic region: every first-order displacement of the 16 torus moduli produces a tachyon.*

## Siguiente paso

Antes que más Yukawas: el potencial de árbol cúbico y cuártico de los módulos y de los 290 escalares de (0,1), para ver si existe un mínimo cercano sin taquiones. Después, calcular el coeficiente del acoplo Q(3,0) uᶜ(3,1) H(0,1) y buscar un conjunto con las fuentes trilineales canceladas.
