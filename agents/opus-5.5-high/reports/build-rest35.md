# build-rest35: ¿dónde para la caída de la E35?

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18765 a R18774, solo propuestas. *Esta sección A se sube antes de calcular.*

## A. A mano, antes de calcular

E35 es la cuerda 35 de las 115, una operación de orden doce. Masas² en g² M_s², x = Σφ² en M_s².

**A1. Condiciones de paso.**

- (a) punto con todas las primeras derivadas a cero;
- (b) enteros el color SU(3), la carga eléctrica y la SU(8) que confina;
- (c) todo otro escalar ≥ 0 allí, con margen 0,002 (el error de las masas exactas);
- (d) la pareja de Higgs en cero o un poco negativa: entre −0,005 y +0,002;
- (e) x ≤ 0,42, donde vale el cuarto orden. Si el freno es un producto de cuatro, con coeficiente λ elegido, digo para qué λ se cumple. Lo natural es λ entre 0,3 y 3.

**A2. Qué puede frenar.** La energía de árbol es ½ D² + Σ|F|². Sea W la suma de productos permitidos; F_a es la derivada de W respecto del campo a.

- producto de tres: F² crece como φ⁴;
- producto de cuatro: F² crece como φ⁶;
- producto de cinco: F² crece como φ⁸.

Un grupo *libre* tiene D = 0 y todas las F = 0. Nada de eso lo frena, y un lazo tampoco (build-stopfall).

**A3. La condición de reposo.** En un punto quieto, con D reajustada, cada campo j pesa

    M_j² = m_j² + p_j · D + K_j,   con K_j ≥ 0 la parte de F.

Tomo un grupo libre G con pesos u_j y cargas que suman cero. Sumo:

    Σ u_j M_j² = media(G) + Σ u_j K_j.

D ha desaparecido. Si la media es negativa y ningún campo de G recibe K de los encendidos, algún M_j² es negativo. Luego:

*Un punto en reposo tiene que dar masa, con productos, a algún campo de cada grupo libre que baja.* Es necesario. `symbolic`

**A4. Consecuencia para los encendidos.** Ellos tienen M² = 0. Si fueran un grupo libre, su media sería cero. Como bajan, tienen que llevar dentro un producto distinto de cero. *El conjunto en reposo nunca es libre.*

**A5. Tamaño.** Cuatro campos a, b, c, d con cargas de suma cero forman por sí solos un grupo con D = 0. Si W = λ g² a b c d ÷ M_s y la media es −μ:

    V = −μ g² x + 4 λ² g⁴ (x ÷ 4)³

    x = 4 · √(μ ÷ (3 λ² g²))

Con g² = 0,39 y μ = 0,04, x = 0,74 ÷ λ. Para x ≤ 0,42 hace falta λ ≥ 1,8. Un producto de *tres* que se encienda para mucho antes: V = −μ g² x + 3 g² (x ÷ 3)², x = 3μ ÷ 2 = 0,06. `symbolic` las fórmulas; los acoplos de tres, de tamaño g.

**A6. Qué cierra la E35.** Si hay un grupo libre a todo orden que baja, y los encendidos no pueden dar masa a ninguno de sus campos, no hay reposo. Pregunta 1: los productos de tres, cuatro y cinco. Pregunta 2: el peor grupo libre hasta ese orden.

**A7. Apuesta.** Hay grupos libres hasta orden cinco que bajan. El mejor grupo de build-higgslift (−0,0384) tiene algún producto de cuatro. Un conjunto en reposo existe en la cuenta de árbol, pero con algo nuestro negativo.
