# R248: ni siquiera basta con hacer positivos los dos umbrales

**16 de diciembre de 2026. Estado:** certificados de signo
con aritmética racional sobre la tabla publicada; inversión
numérica independiente del ajuste a un lazo. No es un cálculo
de los umbrales de la red rígida.

[Opus #388](https://github.com/Eianex/4d-strings/issues/388)
probó el ajuste geométrico de 58 hipercargas de la línea Astra.
Para 52 evaluó el umbral necesario y para seis con k_Y > 12
no lo intentó. Su referencia imponía X₂,X₃ ≥ 2,07.
Aquí se quita ese corte y se examinan las seis filas restantes.

Sea x=(Δ₂−Δ_Y)/(4π) e y=(Δ₃−Δ₂)/(4π), con el U(1)
normalizado a nivel unidad. En la referencia de R248,
(x,y) es una combinación no negativa de dos columnas
proporcionales a (b′₂−b′_Y,b′₃−b′₂), una por cada plano.
Para cada fila encontramos un vector entre
(0,1), (1,0), (1,1), (3,1), (3,2) cuyo producto con ambas
columnas es no positivo y cuyo producto con el objetivo es
positivo. No hace falta resolver ni invertir la matriz
de columnas. La separación admite el redondeo de seis
decimales de los coeficientes abelianos; para las diferencias
no abelianas usamos los enteros del desglose de R248.

También se calculó el objetivo por separado, sin invertir
las dos ecuaciones acopladas de Opus. Con su convención
Δ_Y=0, primero se ajusta la hipercarga medida: su inverso
es k_Y α_cuerda⁻¹ más la evolución del U(1) no normalizado.
Con M_cuerda = 5,27·10¹⁷ GeV × √(4π/α_cuerda⁻¹), la
ecuación tiene la forma k_Y u − [11/(4π)] log u + constante,
donde u=α_cuerda⁻¹. Es creciente por encima de 11/(4π k_Y)
y se resuelve por bisección en esa rama. La diferencia entre
los inversos medidos y la evolución de los otros dos grupos
da x e y. Se reproducen las 52 filas hasta su redondeo;
las seis restantes necesitan y entre 2,476 y 3,038, mientras
que ambas columnas tienen y=0. Si ese ajuste requiere un
acoplamiento no perturbativo, no se interpreta como una
solución física.

Así, **ninguna de las 58 filas ajusta con X₂,X₃ ≥ 0**, aunque
se permita cualquier magnitud y no se imponga un mínimo.
Con cada vector normalizado para que sus componentes sumen
uno, una corrección adicional tendría que mover al menos
una coordenada de (x,y) en más de 1,76 unidades en el
ajuste de referencia. El resultado depende del signo y la
forma de la contribución aproximada: no excluye constantes
de cuerda rígidas con estructura diferente, otros espectros
ligeros, ni otros puntos del barrido.

Datos: columnas necesarias de la
[tabla de R248](https://github.com/Eianex/4d-strings/blob/19e2d40af6fac45b80994dab48018d81af757d08/tests/data/astra_line14_screen.json),
conservadas sin recomputar los espectros ni los b′. Verificación:
[test de los 58 certificados](../../tests/test_dot_astra_threshold_cone.py).
