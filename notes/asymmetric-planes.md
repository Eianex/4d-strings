# R086 y R087 · Giros asimétricos y el origen de las etiquetas distintas

Registros R086 y R087. Continúan la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código con aritmética exacta en
`tests/test_asymmetric_planes.py`.

Recordatorio de [R082](plane-order-sources.md). El trío estricto de R039 pide
un plano de ángulo 1/2 y otros dos cuyos ángulos sumen 1/2, con etiquetas
distintas. Entre los nueve Z_N supersimétricos de D = 4 lo cumplen Z₆-II
(1/6, 1/3, 1/2), Z₈-II (1/8, 3/8, 1/2) y Z₁₂-II (1/12, 5/12, 1/2). Si el giro
también es un automorfismo de la red E₆, solo queda Z₆-II.

## R086. Giros asimétricos

En un giro asimétrico, la izquierda y la derecha giran de forma distinta. El
giro supersimétrico solo actúa sobre la red derecha, así que la condición de
R082 pasa de la E₆ izquierda a la red derecha. Recorremos las 16 redes de
raíces de rango seis con todos los enlaces simples: sumas de A_n, D_n y E₆.
Para cada una calculamos los polinomios característicos de sus automorfismos
sin dirección fija. Los automorfismos son el grupo de Weyl, las simetrías del
diagrama de Dynkin y las permutaciones de componentes iguales. Una permutación
cíclica de m copias con producto h tiene polinomio característico
charpoly(h)(x^m).

**Resultado (numérico, exacto).**

* Control: E₆ reproduce la lista de R082, {Z₃, Z₄, Z₆-I, Z₆-II, Z₁₂-I}.
* Con todos los automorfismos, el trío estricto deja **solo Z₆-II** en cuatro
  redes: A₁+A₂+A₃, A₁+A₅, A₂+A₄ y E₆. En las otras ocho redes que admiten el
  trío sobreviven Z₈-II o Z₁₂-II: A₁⁶, A₁⁴+A₂, A₁²+A₂², A₁²+D₄, A₁+D₅, A₂³,
  A₂+D₄ y D₆.
* La red derecha de R083, **A₂ ⊕ D₄, admite los tres**: Z₈-II y Z₁₂-II usan la
  trialidad de D₄ o elementos fuera de su grupo de Weyl.
* Si el giro debe estar en el grupo de Weyl, A₂ ⊕ D₄ solo admite Z₆-II. Esos
  elementos actúan trivialmente sobre el grupo discriminante, como la θ de
  R083 y la compleción sin giro izquierdo de [R085](other-completions.md).
  Con esa condición, el trío da Z₆-II en A₁+A₅, A₂+D₄ y E₆, pero **Z₈-II en
  A₁+D₅**, que repite el orden ocho.

**Lectura.** Con giros asimétricos, el criterio de R082 ya no selecciona por sí
solo. Selecciona Z₆-II en la red derecha de la línea (A₂ ⊕ D₄) solo con giros
de Weyl, y no en todas las redes: A₁ + D₅ es un contraejemplo explícito.

## R087. ¿De dónde salen las etiquetas distintas?

En R082, «a y b tienen etiquetas distintas» era una elección. Sin ella,
sobrevive también Z₄ con ángulos (1/4, 1/4, 1/2).

**Lema de paridad (exacto).** Leemos los pesos como ángulos, peso =
etiqueta/N (R040). Entonces h(c) = 1/2 da a c la etiqueta N/2, que es el único
elemento de orden dos de Z_N. Si a y b tuvieran la misma etiqueta ℓ, haría
falta 2ℓ ≡ N/2 módulo N. Eso tiene solución **solo si 4 divide a N**.
Ejemplos: N = 6 da 2ℓ ≡ 3 módulo 6, imposible porque 2ℓ es par. N = 4 da
2ℓ ≡ 2, con ℓ = 1. Lo comprobamos para N par hasta 198, y con la regla de
mínimos w(ℓ) = |ℓ|/N hasta N = 60.

**Consecuencias.**

* En D = 4, el trío laxo (etiquetas iguales permitidas) da Z₄, Z₆-II, Z₈-II
  y Z₁₂-II, de órdenes 4, 6, 8 y 12. El caso de etiquetas iguales es solo Z₄.
* Si el grupo de etiquetas cumple N ≡ 2 módulo 4, como el Z₆ de R039, las
  etiquetas distintas no son una hipótesis: salen de la paridad. Entonces
  queda **solo Z₆-II, sin usar la red E₆**.
* En D = 2 el mismo filtro deja (1/6, 1/3, 1/2; 1/3), que repite el orden
  tres. Así que la paridad no fija la dimensión.

**Los mínimos de R046.** En la red de rango seis de R046 (n = 3), los mínimos
por etiqueta son 24h = 0, 4, 8, 12, 8, 4. El peso 1/2 es mínimo solo en la
etiqueta 3. Los tríos de mínimos con c en la etiqueta 3 tienen etiquetas
{1, 2} o {4, 5}. Por tanto los mínimos fuerzan etiquetas distintas y además
los pesos 1/6 y 1/3.

## Conclusión

* «Etiquetas distintas» se deduce del grupo de etiquetas de R039 (Z₆,
  N ≡ 2 módulo 4) por paridad. Con los mínimos de R046 salen además los pesos
  concretos. Junto con R082, el canal de R039 es Z₆-II sin hipótesis extra
  sobre etiquetas. Pero el orden seis sigue siendo una entrada: es el grupo de
  etiquetas de R039.
* Con giros asimétricos, la condición de red pasa a la red derecha. A₂ ⊕ D₄ con
  giros de Weyl selecciona Z₆-II. Con todos sus automorfismos, no.

## Límites

Solo redes de raíces con enlaces simples y rango seis. No incluimos otras
redes de rango seis sin raíces, ni redes que no se separan en izquierda y
derecha. La lectura «peso = etiqueta/N» es la de R040, no una derivación. No
comprobamos que cada giro asimétrico tenga una compleción izquierda coherente.
