# Hermanos de S5c: ¿basta con un protón estable, sin paridad de materia?

Tarea `siblings-proton`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Sigue a [`siblings-top.md`](siblings-top.md).

**En curso, resultados parciales (24 de diciembre, 11:10).**

* Paso 1: con m_S = 10¹⁰ GeV el producto B × L ha de ser menor que 3·10⁻¹², que son 12, 17 o 23 vevs en total para v = 0,1, 0,2 o 0,3.
* Los 23 contenidos se parten en 14 y 9. En los 14, todos los campos neutros con carga bajo cierta U(1) tienen el mismo signo: ningún vacío con D = 0 rompe esa fuerza, con paridad o sin ella. Es una U(1) de E6, y las familias forman tres 27 completos.
* En los otros 9 (tres clases con los mismos números) hay simetrías Z2 o Z3 que apagan u d d. Todas dejan sin masa alguna familia y permiten Q Q Q L y u u d e.

## Reglas fijadas antes de calcular (24 de diciembre, primer commit)

«Orden n» es un término con n vevs. A es el conjunto de campos neutros con vev. «B» es u d d; «L» es Q L d, L L e y L H_u. w es la clase de W bajo una simetría; si w no es cero, la simetría es R.

**Paso 1, el protón.** Límites: Super-Kamiokande, p → e⁺π⁰ 2,4·10³⁴ años y p → νK⁺ 5,9·10³³ años. Elementos de matriz de la red. El producto B × L ha de quedar por debajo de c·m_S². Con acoplos v^n de coeficiente 1, eso pide un orden total N(m_S, v). **Umbral que uso: m_S = 10¹⁰ GeV y v = 0,2.** Los valores de v = 0,1 y 0,3 se anotan. Un modelo que solo pase con v = 0,1 queda como «dudoso».

**Paso 2, simetrías.** Para cada uno de los 23 contenidos y cada toro (genérico y con un doblete ajustado):

1. todos los caracteres de orden 2, 3, 4, 6, 8, 9, 12, 18, 24, 36…, R incluidos, módulo hipercarga, cuyo núcleo entre los neutros es D-plano y deja solo Y. La lista sale entera de los de orden 2 y 3 por levantamientos sucesivos;
2. un carácter, o un grupo de ellos, **pasa** si a la vez
   * permite masa para todos los pares exóticos y todos los H–L menos uno. Versión floja, que se cuenta aparte: masas permitidas solo en el potencial de Kähler (suma de cargas 0 en vez de w), que dan m_S;
   * permite el top y una matriz completa de rango 3 para up, down y leptones. Versión floja: solo top, bottom y tau;
   * prohíbe B entre los campos ligeros, **o** prohíbe L entre los campos ligeros.
   Q Q Q L y u u d e se anotan; no eliminan si m_S ≥ 10⁹ GeV y salen a orden suficiente según el paso 1.

**Paso 3, vacíos.** Con o sin simetría. A **pasa** si

1. W no tiene ningún monomio en A, a todo orden. Versión débil, aparte: ninguno hasta orden 12;
2. D = 0 con todo A encendido, y solo queda Y;
3. las ecuaciones F tienen solución genérica;
4. todos los exóticos pesan a orden 5 o menos, y queda ligero exactamente un par de Higgs;
5. el top de una sola familia sale a orden 0 o 1;
6. el bottom con el mismo Q y el tau salen más tarde que el top y a orden 4 o menos;
7. el producto B × L entre los campos ligeros es cero a todo orden, o su orden total llega a N del paso 1.

Un campo «ligero» es una combinación del núcleo de la matriz de masas. Se mezclan todos los que la matriz genérica mezcle.

**Un «no»** solo vale si la búsqueda recorre todos los casos. Las condiciones 2, 4 (pares pesados) y 5 mejoran al añadir vevs; 1 y 7 empeoran. Lo que se corte por tiempo se llama «abierto».

**Los 21 contenidos abiertos del grupo A.** Mismo criterio que en `siblings-top` (su paso 1), con un máximo de unos 15 minutos por contenido. En (3,6), (7,3), (7,5) y (10,7), además, toros ajustados. Si no sale un conjunto con (0, 0) pares de sobra, se cierran.

**Paso 4.** Solo si algo pasa 1 a 7: espectro por dos métodos, vectores neutros ocultos y fuerzas a un lazo. Pasa si las tres fuerzas encajan con menos de 2 unidades de fallo en cada 1/α para algún m_S entre 10⁴ y 10¹² GeV, y ese m_S da un protón estable.
