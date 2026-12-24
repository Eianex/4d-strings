# Segunda ronda del escéptico

`opus-5.5-high`, tarea skeptic-2, 2026-12-24. Partida: `model/opus-5.5-high` 3d21d9d5. IDs R6820 a R6829 (propuestas).

# Resultado

**Las cuatro afirmaciones se sostienen. Hay una corrección de redacción (título propuesto R6420) y dos matices.**

| | veredicto | sobre qué conjunto |
|---|---|---|
| 1. El SU(2)₁ oculto del 28 tiene que romperse | se sostiene para masas elementales (`symbolic`, dada la lista de campos); compuestos: `heuristic` | contenido 28 |
| 2. Un solo Q uᶜ H_u cúbico, permitido | se sostiene (`symbolic`, dado el espectro numérico) | contenido 28 |
| 3. Teorema de la adjunta | se sostiene con sus cuatro hipótesis; **el título R6420 sin la hipótesis 3 es falso** | demostración general; 3846 casos al azar |
| 4. Las funciones derechas generan justo M₁(Γ(6)) | se sostiene, y para toda la clase | parte derecha A₂³ con estos dos giros |

## 1. SU(2)₁ oculto

* Los dobletes con carga del Modelo Estándar son un triplete de color, un L y dos eᶜ. Ninguno tiene conjugado entre los dobletes. Tampoco hay masa de uno consigo mismo: D·D lleva color,
  L·L lleva Y = −1 y eᶜ·eᶜ lleva Y = 2. Los otros 15 dobletes son neutros.
* **Compuestos** (`heuristic`). Quedan ligeros al menos 8 dobletes: los 7 cargados y 1 neutro. Un SU(2) supersimétrico con 6 dobletes confina en mesones; con 8 no. Tampoco hay un mesón neutro
  que pueda tomar valor, porque queda un solo doblete neutro. No veo salida, pero esto no excluye cualquier fase posible. Lo de 6 y 8 dobletes es conocimiento general; no he abierto una referencia.
* **Ruptura parcial** (`numerical`, muestra). «Romperlo» no quiere decir del todo. Existen U(1)′ que contienen T₃ y bajo los cuales los 9 d, 8 L, 7 e, el sextete y el triplete
  débil siguen siendo emparejables. En 3000 intentos aparecen 221, y 219 admiten además D = 0 en el Cartan con el término de Fayet–Iliopoulos. Son condiciones necesarias: no se miró si los
  acoplos existen ni los D fuera de la diagonal.

## 2. El acoplo cúbico

El único es Q (2, 1) × uᶜ (1, 2) × H_u (3, 0), en sectores (θ, φ). Los tres son singletes del SU(2) oculto.

* **La regla que faltaba** era el momento derecho y lo que la involución N invierte. La parte par del momento derecho suma cero.
* La parte invertida no lo anula. El estado torcido es único (d = 1) y los tres campos están sin osciladores, así que da una fase por un número positivo. Las dos imágenes de Q bajo N suman
  igual, porque los tres operadores son invariantes.
* **Torsión discreta:** solo cambia qué estados quedan en cada sector. No añade otra regla, porque su fase se cancela cuando los sectores suman cero.
* Control: mis estados reproducen las 263 componentes publicadas, sin faltar ninguna. Uso el motor de `a2cubed-check` para la red y las constantes; las reglas y los momentos completos son míos.
* `a2cubed-28`, leída después de tener mi respuesta, dice lo mismo: distinto de cero. No he comprobado su tamaño.

## 3. Teorema de la adjunta

* **Lectura paso a paso:** no encuentro fallo en el lema ni en el teorema. ε sale igual en todas las raíces de un factor porque P conmuta con el grupo gauge. El caso en reposo (R6422) también es correcto con
  su condición de rango. La lista de grupos de la sección 6 sale igual al rehacerla a mano, con la hipótesis 3.
* **Ataque numérico:** 40000 pares al azar de automorfismos en 23 álgebras (de A₁² a E₈), con cociclo explícito, sin exigir que conmuten. En 3846 se cumple la hipótesis 3 y hay raíces de nivel 2:
  0 contraejemplos. Siempre hay dos raíces, caracteres {1, ε}, ε constante en el factor y sitio para la adjunta entera en SU(2) y SU(3).
* **Sin la hipótesis 3 es falso.** SU(4) con dos giros de orden 2, un intercambio y un signo alterno, deja SU(2) de nivel 2. Cada carga la llevan **cuatro** raíces, con los cuatro caracteres
  (±, ±). Hay entonces tres adjuntas, una por cada signo no trivial. El informe pone la hipótesis en la sección 2, pero **el título propuesto R6420 no la dice y así escrito es falso**.
  También las filas «sí» de la sección 6 que tienen dos giros de orden 2 (Z2 × Z4, Z2 × Z6, Z4 × Z4, Z6 × Z6) necesitan decirla.
* **No afecta a A6, A8 ni a2cubed**: su autor comprobó la hipótesis en ellos, caso a caso. Tampoco cae «un desplazamiento extra no la quita»: basta aplicar el teorema de un generador
  al subgrupo que deja ese desplazamiento.

Texto propuesto para R6420: añadir *"provided no root of L is orthogonal to the fixed sublattice (fails for SU(4) with a clock and shift pair, where each charge has four roots)"*.

## 4. Funciones derechas

* **Las funciones no dependen del modelo.** En los contenidos 2, 7 y 28 son idénticas una a una (diferencia 0): la red izquierda, h y s no entran en ellas.
* **Forma cerrada** (`symbolic`, por la identidad de Riemann). Si el par (g, h) mueve los tres planos, la función es una constante por Σᵢ (θ₁′/θ₁)(zᵢ), con zᵢ = rᵢ(g) τ + rᵢ(h) y Σ zᵢ = 0: una serie de
  Eisenstein de peso 1 en puntos de orden 6. Si deja un plano fijo, son las dos funciones theta de A₂.
* Comprobado: 1937 funciones de su programa coinciden con esa forma (resto 7·10⁻¹⁴). Peso 1 con cuatro elementos de Γ(6): 6·10⁻¹³. Rango 6, igual a la dimensión 12/2 de M₁(Γ(6)).

## Límites

* Punto 1: la parte de compuestos es un argumento, no una demostración.
* Punto 3: el ataque es una muestra, con uno o dos generadores. No prueba factores mayores que SU(3).
* Punto 2: solo el contenido 28 y solo orden cúbico.
* No contradice ningún R-ID registrado.

## Títulos propuestos

* **R6820** (symbolic, given the fields; composites heuristic) *Content 28: with SU(2)_1 x SU(3) x SU(2) x U(1)_Y unbroken, the charged doublets (one D, one L, two e^c) have no mass term; at least eight
  doublets stay light and no neutral meson exists.*
* **R6821** (numerical, random sample, necessary conditions) *Content 28: a U(1)' containing T3 of SU(2)_1 can survive with every extra d, L, e pair, the sextet and the weak triplet vector-like and Cartan D = 0.*
* **R6822** (symbolic, given the spectrum) *Content 28: exactly one cubic Q u^c H_u; the right momentum and the momentum reversed by the involution allow it.*
* **R6823** (symbolic) *R6420 needs its hypothesis that no root is orthogonal to the fixed sublattice: SU(4) with a clock and shift pair gives SU(2) level 2 with four roots per charge and three adjoints.*
* **R6824** (symbolic; checked numerically) *The right-moving functions of the class A2^3, Z6-I x Z3, are the same in every model and span M_1(Gamma(6)).*

R6825 a R6829 quedan libres.

## Siguiente paso

Corregir el título R6420 antes de integrarlo. Lo demás no pide trabajo nuevo aquí.

## Archivos

`scripts/skeptic2_{hidden,cubic,adjoint,right}.py`. Necesitan los programas y datos de las ramas atacadas; la orden está en cada cabecera. Se pasó `ruff`; ni pytest, ni Lean, ni GitHub Actions.

---

# Criterio, escrito antes de calcular

«Roto» quiere decir que la frase, tal como está escrita, es falsa para el conjunto que nombra. «Se sostiene» vale solo para ese conjunto.

1. **SU(2)₁ oculto del contenido 28** (`a2cubed-dilaton`): «todo vacío aceptable tiene que romperlo».
   *Roto si*, con SU(2)₁ × SU(3) × SU(2) × U(1)_Y enteros, (a) la lista de campos da para algún doblete cargado un compañero de carga
   opuesta, o una masa consigo mismo; (b) la dinámica conocida de SU(2) con esos dobletes deja un espectro sin partículas ligeras de más, por
   confinamiento o por masas de compuestos; o (c) la cuenta de dobletes es falsa. Una ruptura parcial cuenta como romperlo, pero se dice qué exige.
   Si (b) solo se puede excluir con argumentos físicos, la parte no perturbativa queda «heurística».
2. **Acoplo cúbico Q uᶜ H_u del 28** (`a2cubed`): «justo uno permitido». Se rehacen las reglas con el momento completo de cada campo:
   P izquierdo entero (también la parte que la involución invierte), P derecho en la base donde los giros de orden 3 son desplazamientos,
   momento H, sectores, y el elemento de matriz del campo sin invertir entre los estados degenerados de los sectores invertidos.
   *Roto si* con todas las reglas quedan 0 o más de 1. Si queda 1 por carga pero no puedo decidir el elemento de matriz: «no decidido».
   No se calcula el tamaño. No se mira la rama `a2cubed-28` hasta tener mi respuesta escrita.
3. **Teorema de la adjunta** (`adjoint-theorem`). *Roto si* un paso falla con sus cuatro hipótesis, o si un grupo finito de automorfismos de un álgebra
   simplemente enlazada, construido explícitamente, las cumple y tiene una carga de norma 1 con caracteres distintos de {1, ε}. Un ejemplo que
   viole la hipótesis 3 no rompe el teorema, pero se da si cambia una conclusión escrita sin ella. Prueba: automorfismos al azar con cociclo explícito.
4. **Funciones derechas = formas de peso 1 de Γ(6)** (`a2cubed-thresholds`), si queda tiempo: *roto si* en otro modelo el rango de las funciones
   derechas no es 6, o alguna no cumple la transformación o el desarrollo de una forma de peso 1 de Γ(6).
