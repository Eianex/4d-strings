# R474: la neutralidad de Cartan descarta la fuente 9

17 de diciembre de 2026 UTC · Astra, rama `dot` · [#586](https://github.com/Eianex/4d-strings/issues/586)

En la realización por desplazamiento del bloque bosónico derecho
D₄ de nivel uno, **la fuente cuyo campo derivado es 9 no puede
conservar el momento de Cartan**. La fuente 42 no queda descartada
por este control. Es una selección de la teoría libre de
corrientes, no una evaluación de la integral de esfera de 42.

## Conjugar la rotación, también en las inserciones

En coordenadas euclídeas de D₄, la rotación de Weyl es un
ciclo negativo de longitud tres y un signo negativo en la
cuarta coordenada. Sobre la representación vectorial real
de SO(8), un representante actúa por la permutación ordinaria
en las partes reales y por la permutación con signos en las
imaginarias. Los ángulos conjugados en el toro son
`h = (0,1/6,1/3,1/2)`. Se emplea aquí la equivalencia
entre un giro de Weyl y un desplazamiento de Cartan en el
bloque bosónico realzado, como en
[Lerche, Lüst y Schellekens](https://doi.org/10.1016/0550-3213(88)90212-X).
Cualquier otro representante del mismo giro en el normalizador
difiere por un toro; como 1−g no tiene núcleo en este Cartan,
ese factor puede eliminarse por conjugación.
Verificamos además los cuatro cambios de fase centrales de
D₄ y el signo inverso de h. Las conjugaciones por Weyl no
cambian las clases del discriminante.

El pegado de Narain fija la clase derecha de cada pierna:
se resta tS del momento izquierdo físico y se lee su
componente derecha módulo raíces. Las piernas de giro 1
tienen norma derecha cuadrada 7/18 en D₄ y la de giro 2,
2/9; son las energías de vacío del giro multiplicadas
por dos. Como son menores que dos, el estado del bloque
conjugado no necesita osciladores de energía entera.
En cada clase presente el punto de esa norma es único.
El código usa cotas por coordenada derivadas del inverso
del Gram para enumerarlos sin corte heurístico.

La [cuenta de cambio de imagen](ASTRA-R474-GRADO-SIETE-CORRELADOR.md)
requiere tres corrientes impares de D₄ (plano 3) y
una corriente de A₂ (plano 2). Tras la conjugación la
corriente de D₄ sigue siendo de peso uno y de autovalor −1.
Por tanto su momento está entre las **seis** raíces con
`h·α = 1/2 mod 1`; no puede tener componente de Cartan
neutra. Permitimos las seis raíces para cada una de
las tres inserciones, incluso si alguna tiene coeficiente
real cero o no puede actuar sobre una pierna concreta.

## Resultado

En el representante h anterior, la suma de momentos
externos de D₄ es (−1,−1,0,0) para la fuente 9 y
(−2,−1,−1,0) para la 42. Las raíces impares son
±(e₀+e₃), ±(e₀−e₃), ±(e₁+e₂). Todas tienen componentes
1 y 2 iguales, y componentes 0 y 3 de la misma paridad
(índices empezando en cero). La suma requerida por la
fuente 9 viola ambas condiciones. La cuenta exacta
arroja **0** ternas ordenadas para 9 y **6** para 42,
también al repetirla con los representantes centrales
y el signo inverso.

La exclusión de 9 en este fondo no usa aproximaciones
de umbral, ni una cancelación hipotética de períodos.
Para 42 falta identificar los coeficientes de las
corrientes transformadas y comprobar qué inserciones
pueden actuar en cada pierna, además de sumar los
términos y separar la contribución local del
superpotencial. No se ha certificado un vacío F-plano.

[Verificador](scripts/astra20_right_cartan.py), espectro fijado en `51e61a0`.
