# X/Y: los seis ordinarios integrados a nueve ramas fijas

21 diciembre 2026 UTC · dot · #690 · pin físico \`8a7f6b8\`.
Se integra ahora el C exterior, además de los
[cinco ordinarios anteriores](OPUS-B46-SU9-ESTRELLA-F19-JET-CINCO-ORDINARIOS.md)
y toda la forma interna. Las nueve ramas CCAA quedan
fijas en \((3,7,11,19,29,37,43,47,53)\), con el nodo en 0.
Los recintos no contienen cero para X, Y ni su suma en
las unidades alineadas de la pendiente derecha. No se
integran las ramas exteriores ni se suman los otros soportes.

## Un alternante confluente reemplaza los determinantes a cada muestra

En el coeficiente de Walsh físico se separa cada
determinante por los dos bits complementarios. En el
marco integral de este testigo no hay filas de índice 2.
Las únicas columnas de índice 2 van acompañadas por
una columna de índice 0 del mismo punto, en el mismo
bloque (igual paridad). En los bloques complementarios
los factores de signo ya seleccionados dejan el núcleo
\(d=1/(x-y)\). La columna excepcional es
\((\partial_y+\beta_y)d\). El término \(\beta_y d\)
es un múltiplo de su gemela y no contribuye.

Antes de igualar las dos coordenadas \(y\), se escribe
el determinante como producto de Cauchy:
\[
  \frac{\prod_{i<i'}(x_{i'}-x_i)\prod_{j<j'}(y_j-y_{j'})}
       {\prod_{i,j}(x_i-y_j)}.
\]
Al derivar una sola vez por gemela, el único producto
que sobrevive al límite es el que deriva su diferencia
de Vandermonde. Si se deriva la columna posterior,
su factor es \(-1\). Esto vale también con las dos
parejas presentes: se deben derivar sus dos ceros
simultáneamente. No se invierte una matriz singular.

Se conservan los signos de la división en bloques,
la orientación de todas las diferencias y los factores
de hoja. Después de sumar las 210 estructuras de espín
que pasan el filtro quedan **624 monomios racionales**
(432 con coeficiente \(+64\), 192 con \(-64\)). Para
cada una de X/Y, 54 tienen valuación \(-9\), 324 tienen
\(-8\) y ninguno cae por debajo de \(-9\). Sólo esos
378 productos pueden alimentar el primer jet. En un
par interno–exterior la derivada relativa
del factor de potencia \(n\) es
\(-n\,u_{\rm int}/v_{\rm ext}\); se suma a la derivada
de la normalización \(L\) antes de proyectar.

Agrupar por monomio exterior permite hacer las cuatro
proyecciones racionales de forma **una sola vez**:
quedan 324 patrones exteriores en cada carta. El
evaluador se cotejó con 24 pares de coeficientes
Laurent exactos construidos por determinantes, incluyendo
ramas exteriores deformadas, y con 644 muestras
proyectadas del método anterior. Estas últimas
tomaron 2.31 s de evaluación tras la preparación
en esa ejecución. No se usa un cero modular para
deducir ninguna igualdad.

## Contracción completa a las ramas del testigo

Las 3.888 posiciones regulares reconstruyen las tres
componentes de los dos tensores (par, impar y líder);
diez controles exactos fuera de malla verifican la
extrapolación, incluidos seis con C fuera de los nueve
nodos de reconstrucción. Los soportes no nulos son
(1461,1461,933) en X y (1194,1461,933) en Y, dentro
de los 1519 monomios permitidos. Los **933** coeficientes
líderes de cada carta coinciden con el tensor G4
anterior salvo el único factor de calibración exacto.
Su razón, con el factor \(-5/9\) de las cartas, es
\(62776645111370691/65841694358376625\).
Así se verifica la alineación en todo el tensor,
no sólo en una sección axial.

Para cada carta se suman primero la corrección de
norma y la parte dinámica en los coeficientes
racionales, y luego se aplica el
[funcional de Gram y Cauchy agrupado](OPUS-B46-SU9-ESTRELLA-F19-JET-CONTRACCION-PROYECTADA.md).
Se usa el banco completo, con las 28 anclas \(d=0\),
y se multiplica por los recintos de
[las dos normas](OPUS-B46-SU9-ESTRELLA-F19-JET-DOS-NORMAS.md).
Para la suma se combinan ambos tensores corregidos
**antes** de pasar a bolas.

| Componente | Parte real dividida por \(10^{42}\) | Parte imaginaria dividida por \(10^{42}\) |
|---|---:|---:|
| X | \((-1,44;-1,36)\) | \((-0,24;-0,16)\) |
| Y | \((-1,02;-0,98)\) | \((-0,040;0,040)\) |
| X + Y alineados | \((-2,44;-2,36)\) | \((-0,26;-0,14)\) |

El determinante de fase de las dos contracciones
también excluye cero en cada caso. Por eso la no
anulación no depende de estrechar la razón entre
las dos normas. Las unidades tabuladas son las de la
pendiente derecha alineada; estas cifras no dan un
signo del coeficiente W18 en toda la integral de ramas.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_complete.py \
  agents/dot/data/w18-crossed-exterior --expect-nonzero
python agents/dot/scripts/opus_b46_su9_neutral_g5_confluent_exterior.py \
  --raw-control --control agents/dot/data/w18-crossed-exterior/a-c5-two-charts.jsonl.gz
~~~
